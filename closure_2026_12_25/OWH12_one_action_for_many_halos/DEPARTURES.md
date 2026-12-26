# OWH12 departures

## D1. The free flux in the middle of the wall (25 December, 20:55 EST, after the wall set had been read)

Sabotage (i) missed its line at first: the free flux was ill on **8 of 30** patches in the wall on each footing, and the page asks for a third. The reason is a fault of the program. At 0.75 of the threshold, the middle of the step, the slope does not change with the flux. The free flux's own number K = dP/ds is then 1/0, and the program had put 0. Those six patches gave nonsense (omega^2 of 1e72 k^2, or one motion too few). They are now taken a millionth below and a millionth above 0.75. STA1's formula 3 says what to expect there: 1/K goes to 0, the first bracket is positive, the second negative because the slope points inward, so it grows. **This turns a failed check into a passed one, after the reading, and is said on the result page.** The own pull does not need K; its patches are as they were.

The free flux has no extra motion along itself, so 10 of the 30 patches could never be ill. The page did not think of that.

## D2. The grid of A5 (25 December, 20:40 EST)

The page did not say how fine. With 72, 112 and 160 cells a side the worst of the 12 bits is off by 7.67, 3.25 and 1.58 per cent: it falls with the square of the cell, so it is the grid. The line is 2 per cent; the finest grid is the one that is read. All three outputs are kept. A6 passes on all of them.

## D3. A5 and A6 have one output, not two

With a0 = 1 the slow equations have no footing in them. The page asks for both footings; the numbers are the same.

## D4. Beside the vote: [owh12_lam.py](owh12_lam.py)

How small lam may be, printed without a vote.

Termination line: OWH12 departures; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
