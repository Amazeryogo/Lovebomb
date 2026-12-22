# lovebomb website

A Flask site around [lovebomb](../README.md). It is separate from the package: it uses only lovebomb's public
functions, has its own requirements, and nothing in `lovebomb/` knows about it.

## Run it

```bash
cd website
python -m venv .venv
.venv/bin/pip install -e .. flask
.venv/bin/python app.py
```

Then open <http://127.0.0.1:8000>. Set `PORT` to use another port.

## Pages

| Page | What it does |
| --- | --- |
| Workspace | Functions, equations, ODEs, PDEs and systems, one per line, with conditions, ranges and constants |
| Formulas | Reads a formula such as `E = hc/lambda`, fills in constants, solves for the empty box with units |
| Circuits | DC, AC and transient answers from a netlist |
| Beams | Reactions, shear, moment and deflection |
| Finance | Loans, bonds, options, portfolios, risk and stochastic calculus, grouped by topic (`lb.finance`) |
| Toolkits | A form for each function in lovebomb's toolkits, with search and worked examples |
| Read a document | Equations from a PDF or picture. Needs `pip install -e "..[ocr]"` |

## How it works

`app.py` never calculates anything itself. It sends each request to a worker process (`engine.py` starts them,
`worker.py` is what they run), and a worker that passes the time limit is killed and replaced. lovebomb's
definitions are cleared before every request.

| Setting | Default | Meaning |
| --- | --- | --- |
| `LOVEBOMB_WORKERS` | 2 | calculations at the same time |
| `LOVEBOMB_TIME_LIMIT` | 20 | seconds for one calculation |
| `LOVEBOMB_READ_TIME_LIMIT` | 180 | seconds for reading a document |

## Before putting it on the internet

`python app.py` is for your own computer. lovebomb's parser ends in Python's `eval`, so the site refuses text that
looks like code, and workers refuse to write files, read files outside Python's folders, start programs or use the
network. Those checks run inside Python and are not a sandbox. For a public site, also:

- run it in a container with no network access of its own, a memory limit and an unprivileged user;
- serve it with a WSGI server, using one process and several threads (each process starts its own workers), for example
  `gunicorn -w 1 --threads 8 --timeout 200 app:app`;
- put HTTPS and a request rate limit in front.

Two parts of lovebomb are left out because they evaluate text as Python: `discrete.quantified` and the `algebra`
toolkit.

## Tests

```bash
python -m pytest website/tests
```

`examples.json` holds the example inputs, collected from the wiki by `python build_examples.py`.
