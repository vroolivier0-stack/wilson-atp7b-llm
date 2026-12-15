"""
src/wilson_llm/generation/provider.py

Abstraction du provider LLM (Protocol) + implémentations concrètes.

DÉCISION RÉVISÉE (session) : la V1 initiale imposait Anthropic, donc une
clé API payante obligatoire, pour le fonctionnement normal du MVP. C'est
refusé -- le MVP doit fonctionner avec un LLM LOCAL GRATUIT, sans
WILSON_LLM_API_KEY. Provider par défaut désormais : Ollama.

STREAMING AJOUTÉ (session -- correction de la lenteur PERÇUE, pas de la
lenteur réelle) : qwen2.5:7b sur CPU met 45-110s à produire une synthèse
complète -- ce temps ne change pas avec le streaming. Ce qui change : le
texte apparaît progressivement au lieu d'un écran figé sur un simple
spinner pendant toute la durée. `generate_stream()` yield des fragments de
texte au fur et à mesure, pour un affichage progressif côté dashboard
(st.write_stream). `generate()` (bloquant) reste disponible pour tout appel
qui a besoin du texte complet d'un coup (ex. usage hors interface).

LLMProvider n'est plus un Protocol à une seule méthode -- deux désormais
(`generate`, `generate_stream`), mais reste minimal et sans dépendance à une
implémentation concrète : generation/synthesizer.py et
orchestration/tools.py n'importent jamais AnthropicProvider ni
OllamaProvider directement.

AnthropicProvider est CONSERVÉ, pas supprimé -- toujours disponible comme
alternative si l'utilisateur préfère un provider payant plus capable, mais
n'est plus le choix par défaut de pipeline.yaml et sa dépendance reste
optionnelle dans pyproject.toml (extra "anthropic", pas installée par défaut).

LIMITE HONNÊTE : ni `generate()` ni `generate_stream()` n'ont pu être
testés avec un vrai appel Ollama -- aucun accès réseau dans l'environnement
où ce fichier a été écrit. `generate()` a déjà été confirmé fonctionnel par
l'utilisateur en conditions réelles (session) ; `generate_stream()` suit la
même API REST documentée d'Ollama (paramètre stream=True du client Python
officiel `ollama`) mais reste NON vérifié en exécution. À tester réellement
côté utilisateur.
"""

from __future__ import annotations

from typing import Iterator, Protocol


class LLMProvider(Protocol):
    """Un provider sait produire du texte à partir d'un system + user prompt, en bloc ou en flux."""

    def generate(self, system_prompt: str, user_prompt: str) -> str:
        ...

    def generate_stream(self, system_prompt: str, user_prompt: str) -> Iterator[str]:
        """Yield des fragments de texte au fur et à mesure de la génération."""
        ...


class OllamaProvider:
    """
    Implémentation par défaut du MVP (décision révisée AA-5) : LLM local via
    Ollama, aucune clé API, gratuit. Nécessite qu'Ollama tourne en local
    (`ollama serve`, généralement automatique après installation) et que le
    modèle demandé soit déjà téléchargé (`ollama pull <model_name>`).

    Import du client `ollama` fait à l'intérieur de __init__, pas au niveau
    du module -- pour ne pas forcer cette dépendance sur quelqu'un qui
    utiliserait AnthropicProvider à la place.
    """

    def __init__(
        self,
        model_name: str,
        temperature: float = 0.0,
        base_url: str = "http://localhost:11434",
    ) -> None:
        try:
            import ollama
        except ImportError as e:
            raise ImportError(
                "Le client 'ollama' n'est pas installé. "
                "Ajoute-le à pyproject.toml (déjà fait) puis "
                "`pip install -e \".[dev]\"`."
            ) from e

        self._ollama = ollama
        self._client = ollama.Client(host=base_url)
        self._model_name = model_name
        self._temperature = temperature

    def _connection_error(self, cause: Exception) -> ConnectionError:
        return ConnectionError(
            "Impossible de joindre Ollama en local. Vérifie qu'il tourne "
            "(`ollama serve`, généralement automatique) et que le modèle "
            f"{self._model_name!r} est bien téléchargé (`ollama pull "
            f"{self._model_name}`)."
        )

    def _messages(self, system_prompt: str, user_prompt: str) -> list[dict[str, str]]:
        return [
            {"role": "system", "content": system_prompt},
            {"role": "user", "content": user_prompt},
        ]

    def generate(self, system_prompt: str, user_prompt: str) -> str:
        try:
            response = self._client.chat(
                model=self._model_name,
                messages=self._messages(system_prompt, user_prompt),
                options={"temperature": self._temperature},
                stream=False,
            )
        except ConnectionError as e:
            raise self._connection_error(e) from e
        return response["message"]["content"]

    def generate_stream(self, system_prompt: str, user_prompt: str) -> Iterator[str]:
        try:
            stream = self._client.chat(
                model=self._model_name,
                messages=self._messages(system_prompt, user_prompt),
                options={"temperature": self._temperature},
                stream=True,
            )
            for chunk in stream:
                content = chunk.get("message", {}).get("content", "")
                if content:
                    yield content
        except ConnectionError as e:
            raise self._connection_error(e) from e


class AnthropicProvider:
    """
    Alternative CONSERVÉE, mais plus le défaut du MVP (cf. docstring du
    module). Nécessite le paquet optionnel "anthropic" (pyproject.toml,
    extra "anthropic") et WILSON_LLM_API_KEY renseignée dans .env.
    """

    def __init__(
        self,
        api_key: str,
        model_name: str,
        temperature: float = 0.0,
        max_tokens: int = 1024,
    ) -> None:
        try:
            import anthropic
        except ImportError as e:
            raise ImportError(
                "Le SDK 'anthropic' n'est pas installé (extra optionnel). "
                "`pip install -e \".[anthropic]\"` si tu veux utiliser ce provider."
            ) from e

        if not api_key:
            raise ValueError(
                "api_key vide -- vérifie WILSON_LLM_API_KEY dans .env "
                "(cf. src/wilson_llm/config.py, EnvironmentSettings)."
            )

        self._client = anthropic.Anthropic(api_key=api_key)
        self._model_name = model_name
        self._temperature = temperature
        self._max_tokens = max_tokens

    def generate(self, system_prompt: str, user_prompt: str) -> str:
        response = self._client.messages.create(
            model=self._model_name,
            max_tokens=self._max_tokens,
            temperature=self._temperature,
            system=system_prompt,
            messages=[{"role": "user", "content": user_prompt}],
        )
        return "".join(
            block.text for block in response.content if getattr(block, "type", None) == "text"
        )

    def generate_stream(self, system_prompt: str, user_prompt: str) -> Iterator[str]:
        with self._client.messages.stream(
            model=self._model_name,
            max_tokens=self._max_tokens,
            temperature=self._temperature,
            system=system_prompt,
            messages=[{"role": "user", "content": user_prompt}],
        ) as stream:
            yield from stream.text_stream