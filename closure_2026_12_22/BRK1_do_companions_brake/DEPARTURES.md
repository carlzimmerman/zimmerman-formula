# BRK1 departures and choices not in the frozen file

- **D1 (before any companion was counted by mass on the sky).** In Simba a satellite has no peak mass of its own in the public catalogue. It is given UniverseMachine's median peak mass at its star mass. The model constant stays 0.63 there.
- **D2 (before).** The library's weights, isolation and rings are used as they are; the split by companion mass is added on top (`brk1_real.py`). The sum over companion bins must give WFI5's own counts: checked after the counts exist.
- **D3 (before).** In my chat and in a first draft I said that no lane had split the counts by companion mass. WFI5's program printed a coarse one; the frozen file says so. Those lines are still unread here.
- **D4 (before).** Common errors of the box are taken from its 27 parts at f = 1 and carried as relative errors to every f.
