# Click engine: brute-force, mutating, resumable search with Qwen 4

What it does: keeps populations of candidate formulas for log10 R (R = mass the data need / mass the law gives on
baryons) built from each system's properties, for every failing-gate target (ALL, G11a, G13a, CENTRES, G10c, G2) and each
footing separately. Every generation it mutates and breeds them at random. Every few generations the local Qwen 4
draws 2-3 idea cards from `deck.json` (dead ideas included) and turns the combination into a formula that joins the
population. Rules are frozen in `CRITERIA.md`: a sealed third of every family, a within-family shuffled null, and a
click must beat a model that already knows each family's average, on both footings.

Start (or resume; same command every time), from the repo root:

    nice -n 10 python3 qwen_4_push/QW_MONKEY_LAB/click/click_engine.py --run main

Stop any time: Ctrl-C, or `touch qwen_4_push/QW_MONKEY_LAB/click_runs/main/STOP`. It finishes the generation, saves,
and the start command resumes exactly where it stopped.

See how it is going (any time, even while it runs):

    python3 qwen_4_push/QW_MONKEY_LAB/click/click_report.py --run main

Results live in `qwen_4_push/QW_MONKEY_LAB/click_runs/main/`: `progress.jsonl` (every generation), `hall_of_fame.jsonl`
(every new best with its sealed score), `qwen.jsonl` (every Qwen crossing: cards, reasoning, formula, score),
`state.pkl` (the resumable state), `run_config.json`.

Qwen 4 runs in the background (one call at a time) while evolution runs flat out; each Qwen formula's constants
are tuned before it competes, and the best 5 per target|footing stay in a protected niche. Options: `--no-qwen` (pure random
evolution, very fast), `--pop 200`, `--model qwen4:latest`. Ollama must be running for Qwen crossings; if it is not,
the call is logged as an error and the random evolution goes on. Edit `deck.json` to add cards; it is read at start.

Data: `data_mmr1.json` (MMR1's 258 systems) and `data_g2_g10c.json` (105 HUDs for G10c, the pooled wide binaries for G2).
G0b is a NO-GO by conservation and is not searched. A run started before G2/G10c were added picks them up on restart.

## Monkey v2 (gas fraction added)

Start or resume (Ollama open for Qwen's cards; the v1 run can keep going beside it):

    cd <repo root> && nice -n 10 python3 qwen_4_push/QW_MONKEY_LAB/click/click_engine_v2.py --run v2

Report: `CLICK_RUNS=click_runs_v2 python3 qwen_4_push/QW_MONKEY_LAB/click/click_report.py --run v2`
Stop: Ctrl-C, or `touch qwen_4_push/QW_MONKEY_LAB/click_runs_v2/v2/STOP`. Rules: CRITERIA_V2.md.
