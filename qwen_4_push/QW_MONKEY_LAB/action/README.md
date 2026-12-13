# Action monkeys

These monkeys evolve Lagrangians, not formulas. Each genome F(z, q) has its field law derived symbolically. The genome is killed by health and Newton walls, then graded with ZERO fitted numbers, one action on both footings. The criteria are in `CRITERIA.md`.

Run (resumable; Ctrl-C or `touch ../action_runs/<run>/STOP` saves):

    cd qwen_4_push/QW_MONKEY_LAB/action && nice -n 10 python3 action_engine.py --run a1

Results are written to `../action_runs/<run>/`:
- `hall_of_fame.jsonl`
- `qwen.jsonl`
- `lean_obligations/`
- `run_config.json` (the form-B control)

Qwen 4 crosses geometric idea cards in the background: AQUAL, Born-Infeld, de Sitter, horizon entropy, disformal, two-scale, Unruh, MMR1 wall. Its formulas pass a token filter that rejects decimals. Nothing Qwen writes is executed except through sympy on z, q and the allowed functions.
