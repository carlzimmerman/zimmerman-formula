# Olympus harness, slice 1

A model proposes a claim; code decides what happens to it. The model cannot
pass a verdict, a threshold or a check result. Rebuilt from the May 2026
OlympusFlow design, keeping its queue-and-lakes shape and replacing its
self-graded score.

## Layout

| Path | What it is |
|---|---|
| `harness/store.py` | Append-only, hash-chained record of claims, receipts and lake entries |
| `harness/search.py` | Counted brute-force search over a declared formula family |
| `harness/checks.py` | The three checks: algebra, null, mutation |
| `harness/gate.py` | Reads receipts and the source record, routes to a lake |
| `harness/server.py` | MCP server over stdio, no dependencies beyond numpy and sympy |
| `tests/` | Unit tests, including a round trip through the server |
| `oracle_run/` | OHS1: the frozen test on the 50-constant oracle set, with its record |

## Lakes

| Lake | Meaning |
|---|---|
| mnemosyne | Kept: every check ran and passed |
| tartarus | Data disagree |
| lethe | Unsupported as stated: no source, unit-dependent, does not compute, constant unused |
| labyrinth | Cannot tell: missing check, no power, chance level |
| aletheia | Ground truth; written only by `promote`, which needs a decision file written by a person |

## Run

```bash
python -m pytest -q
```

```bash
OLYMPUS_HARNESS_STORE=./store python -m harness.server
```

Server tools: `register_claim`, `search_family`, `run_check`, `gate`,
`query_lake`, `get_claim`, `promote`, `verify_store`. The server is not
registered with any client by this folder.

## Measured

See `oracle_run/RESULT.md`: 0 of 50 oracle constants kept, 0 of 2,000 random
targets kept, 96 % of tightly measured planted truths kept, and a gate with
the null and mutation rules removed keeps 35 % of random targets.

## Not built yet

The research, proposer and skeptic agents, the second-model cross-read, the
end-of-run review, and a fetch tool that stores source copies.
