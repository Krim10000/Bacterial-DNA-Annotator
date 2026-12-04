from webapp import external_services as es
from webapp import credits


def test_known_services_catalogued():
    names = {s.name for s in es.SERVICES}
    for name in ("P2Rank", "Foldseek", "EnzyMM", "M-CSA", "ProFunc",
                 "COACH", "COFACTOR", "AlloSite", "AlloPred",
                 "GraphSite", "PocketMaster", "PocketMatch", "fpocket"):
        assert name in names


def test_installed_services_are_integrated():
    installed = {s.key for s in es.by_status("installed")}
    assert {"p2rank", "foldseek", "enzymm", "mcsa", "fpocket"} <= installed
    assert es.integrated_keys() == {"p2rank", "foldseek", "enzymm", "mcsa",
                                    "folding_everywhere"}


def test_profunc_is_catalogued_not_called():
    s = es.get("profunc")
    assert s is not None
    assert s.kind == "webservice"
    assert s.integrated is False
    assert s.status == "unavailable"
    assert s.url == "https://bio.tools/profunc"


def test_credits_include_profunc_and_services():
    names = {c["name"] for c in credits.CREDITS}
    for name in ("ProFunc", "COACH", "COFACTOR", "AlloSite",
                 "AlloPred", "GraphSite", "PocketMaster",
                 "PocketMatch", "fpocket"):
        assert name in names


def test_short_credit_lines_exist():
    for key in ("profunc", "coach", "allosite", "graphsite", "fpocket"):
        assert key in credits.SHORT
