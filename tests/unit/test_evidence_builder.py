

def test_population_observations_keep_all_ten_groups_explicitly():
    from wilson_llm.evidence.source_builder import _build_gnomad_evidence

    row = {
        "Allele Frequency": "0.000001",
        "Allele Count": "1",
        "Allele Number": "1000000",
        "Homozygote Count": "0",
        "Allele Count African/African American": "0",
        "Allele Number African/African American": "1000",
        "Allele Count East Asian": "1",
        "Allele Number East Asian": "2000",
        # Les autres populations sont volontairement absentes : elles doivent
        # rester présentes comme "non disponibles", jamais disparaître.
    }
    ev = _build_gnomad_evidence(row)
    assert len(ev.population_observations) == 10
    assert ev.population_observations["African/African American"].frequency == 0.0
    assert ev.population_observations["East Asian"].frequency == 1 / 2000
    assert ev.population_observations["South Asian"].frequency is None
