"""python -m pytest website/tests   (from the repository root)"""
import subprocess
import sys
from pathlib import Path

import pytest

SITE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(SITE))
import app as site  # noqa: E402
from engine import Pool  # noqa: E402


@pytest.fixture(scope="module")
def web():
    site.app.config.update(TESTING=True, WORKERS=2)
    return site.app.test_client()


def post(web, url, **data):
    r = web.post(url, data=data, headers={"X-Fragment": "1"})
    assert r.status_code == 200
    return r.get_data(as_text=True)


@pytest.mark.parametrize("url", ["/", "/formulas", "/circuits", "/beams", "/toolkits", "/toolkits?q=fin",
                                 "/toolkits/thermal", "/toolkits/linalg/eigen", "/read", "/finance", "/toolkits/finance/loan"])
def test_pages_open(web, url):
    r = web.get(url)
    assert r.status_code == 200 and "default-src 'none'" in r.headers["Content-Security-Policy"]


def test_unknown_pages_are_404(web):
    for url in ("/toolkits/nope", "/toolkits/linalg/nope", "/toolkits/discrete/quantified", "/toolkits/algebra"):
        assert web.get(url).status_code == 404


@pytest.mark.parametrize("name, text", site.WORKSPACE_EXAMPLES)
def test_workspace_examples(web, name, text):
    out = post(web, "/", text=text)
    assert 'class="error"' not in out and "data:image/" in out


def test_functions_are_forgotten_between_requests(web):
    assert "<math" in post(web, "/", text="secretfn(x) = 41 x")
    for _ in range(4):                                # both workers
        assert "41" not in post(web, "/", text="g(x) = secretfn(x) + 1")


def test_a_wrong_line_does_not_stop_the_others(web):
    out = post(web, "/", text="x + * 2\nf(x) = x^2")
    assert 'class="error"' in out and "<math" in out


def test_formula_with_units(web):
    r = web.post("/formulas", data={"text": "E = hc/lambda", "made_for": "E = hc/lambda", "v:lambda": "500 nm",
                                    "unit": "eV"})
    assert "2.47968 eV" in r.get_data(as_text=True)


def test_circuit_and_beam(web):
    out = post(web, "/circuits", netlist="V1 1 0 10\nR1 1 2 1k\nR2 2 0 1k", mode="dc")
    assert "<td>5</td>" in out
    out = post(web, "/beams", span="6 m", supports="simple", loads="point 10 kN at 2 m")
    assert "6666.67" in out and "3333.33" in out and "data:image/" in out


def test_tool_shows_the_python_call(web):
    out = post(web, "/toolkits/linalg/eigen", **{"a:A": "2 1; 1 2"})
    assert "lb.linalg.eigen(" in out and "1, 3" in out


def test_finance_page_lists_every_tool(web):
    listed = [n for _, tools in site.FINANCE for n in tools]
    assert sorted(listed) == sorted(site.catalog()["finance"])


def test_finance_tools(web):
    out = post(web, "/toolkits/finance/loan", **{"a:principal": "₹20,00,000", "a:apr": "9%", "a:years": "20", "a:plot": "yes"})
    assert "17,994.52" in out and "2,318,684.59" in out and "data:image" in out
    out = post(web, "/toolkits/finance/bond", **{"a:face": "1000", "a:coupon": "6%", "a:years": "5", "a:y": "7%"})
    assert ">959<" in out.replace(" ", "").replace("\n", "") and "4.452" in out
    out = post(web, "/toolkits/finance/portfolio", **{"a:weights": "[0.5, 0.5]", "a:mu": "10%, 6%", "a:sigma": "20%, 10%", "a:corr": "0.2"})
    assert "8%" in out and "12.04%" in out
    assert "Write" in post(web, "/toolkits/finance/present_value", **{"a:amount": "100", "a:r": "8", "a:T": "5"})


def test_answers_are_escaped(web):
    out = post(web, "/", text="<script>alert(1)</script>")
    assert "<script" not in out and "&lt;script" in out
    assert site.mathml('<math><mi href="x">a</mi></math>') == '<math><mi href="x">a</mi></math>'
    assert not isinstance(site.mathml("<math><script>1</script></math>"), site.Markup)
    assert isinstance(site.mathml("<math><mi>x</mi></math>"), site.Markup)


@pytest.mark.parametrize("text", ["__import__('os').system('id')", "ｅｖａｌ('1')", "[exec][0]('1')", "().__class__",
                                  "open('/etc/passwd')"])
def test_python_is_refused(web, text):
    assert 'class="error"' in post(web, "/", text=text)
    assert 'class="error"' in post(web, "/toolkits/linalg/eigen", **{"a:A": text})


def test_other_sites_and_long_input_are_refused(web):
    assert web.post("/", data={"text": "x"}, headers={"Origin": "https://example.com"}).status_code == 403
    assert web.post("/", data={"text": "x" * 5000}).status_code == 413


def test_endless_calculation_is_stopped_and_the_worker_replaced():
    pool = Pool(1, limit=2)
    try:
        pool.run({"job": "workspace", "text": "x"}, timeout=60)
        out = pool.run({"job": "workspace", "text": "9^9^9^9"})
        assert "longer than 2 seconds" in out[-1]["text"]
        assert any(b["type"] == "math" for b in pool.run({"job": "workspace", "text": "f(x) = x"}, timeout=60))
    finally:
        pool.close()


@pytest.mark.parametrize("code", ["open('/etc/hosts')", "open('made-by-test.txt', 'w')", "os.system('true')",
                                  "subprocess.run(['true'])", "socket.create_connection(('127.0.0.1', 9))",
                                  "os.listdir('/')"])
def test_worker_is_locked_down_even_without_the_parser(code):
    run = subprocess.run([sys.executable, "-c", "import os, socket, subprocess, worker\nworker.lock_down()\n"
                          f"try:\n    {code}\nexcept PermissionError:\n    print('refused')"],
                         cwd=SITE, env={"PYTHONPATH": str(SITE.parent), "PATH": "/usr/bin:/bin", "HOME": str(Path.home()),
                                        "MPLBACKEND": "Agg"}, capture_output=True, text=True, timeout=60)
    assert run.stdout.strip() == "refused", run.stderr
