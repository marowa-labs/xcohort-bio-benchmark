from xcohort.data.labels import gide_label, hugo_label, riaz_label


def test_hugo_labels():
    assert hugo_label("Complete Response") == 1
    assert hugo_label("Partial Response") == 1
    assert hugo_label("Progressive Disease") == 0
    assert hugo_label("Stable Disease") is None


def test_riaz_labels():
    assert riaz_label("PRCR") == 1
    assert riaz_label("SD") == 0
    assert riaz_label("PD") == 0
    assert riaz_label("UNK") is None


def test_gide_paper_rule():
    assert gide_label("CR", 400) == 1
    assert gide_label("PR", 100) == 1
    assert gide_label("PD", 20) == 0
    assert gide_label("SD", 200) == 1
    assert gide_label("SD", 100) == 0
    assert gide_label("SD", None) is None
