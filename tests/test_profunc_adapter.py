from webapp import profunc_adapter as pa


class _Resp:
    def __init__(self, body: str):
        self._body = body.encode()

    def read(self, n: int = -1):
        return self._body

    def __enter__(self):
        return self

    def __exit__(self, *a):
        return False


def test_retired_page(monkeypatch):
    monkeypatch.setattr(pa.urllib.request, "urlopen", lambda *a, **k: _Resp(
        "<html>The service you have requested has been retired and is no longer available.</html>"))
    a = pa.check_availability()
    assert a.available is False
    assert a.status == "retired"
    assert "retired" in pa.cannot_submit_reason()


def test_available_page(monkeypatch):
    monkeypatch.setattr(pa.urllib.request, "urlopen", lambda *a, **k: _Resp(
        "<html>ProFunc submission form</html>"))
    a = pa.check_availability()
    assert a.available is True
    assert a.status == "available"
    assert "asíncrono" in pa.cannot_submit_reason()
