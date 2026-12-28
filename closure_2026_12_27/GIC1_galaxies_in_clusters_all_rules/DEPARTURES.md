# GIC1 departures from the page, in order

- **D1 (27 December, before any program).** Section 1 of the page says "some hundred meetings per billion years at 20 kpc". Done again it is about 30 there (36 with the mean density inside 30 kpc). The reason for the lane stands; nothing in the runs uses the number.
- **D2 (27 December, before any run on an orbit was read).** Known answer 3 failed at first at 150 kpc, by -0.039 against 0.03 ([first output](gic1_check3_FIRST.out)). The fault was in the check: the odds of a hit in one step are 1 - exp(-rate x step), and the check held them against the bare rate. It now takes the rate back out of the odds. The program was not changed.
