# OWH14 departures

## D1. The first solver stood still (25 December, about 21:30 EST, after the reading)

My first solver moved clock and flux at the same time. In two of the three boxes at strength 1 one start stopped short of any answer (left over 2e-3 and 4e-2, where 1e-10 is asked), and by the letter that was E2 missed. It was the solver: given the clock's rate, the flux of least energy is one and easy to find, so it is now found inside, and only the clock's rate is searched for outside. The same starts then reach the answer in 3 or 4 steps. The first logs are kept in `_external_data/owh14/first_solver/`. The boxes, the starts and the lines are the page's.

## D2. At strength 10 and 100 there is no answer, and why (about 21:40 EST)

The page asks for the push at 1, 10 and 100 times gravity's own strength. At 10 and 100 no start finds an answer in any box. **E2 is missed there, and it is no fault of the solver:** [owh14_strength.py](owh14_strength.py) raises the strength step by step from 0.5, and the clock's rate goes down to zero at one place at strength 6.0, 2.4 and 4.5 in the three boxes. With this one term left out the answer goes on to strength 15 at least, where the run stops.

What does it is the even background of charge. Its term in the clock's equation is 3 nu Y (nu the mean density of calm charge, Y the potential). It has either sign and grows with the strength. Section 3, point 1, of the page had claimed that N is positive "at any size" and had left this term aside, with a warning. The claim is wrong as it stands: it holds while 3 nu Y is smaller than the weight of what is there. In nature |Y| is 1e-6 in galaxies and 4e-5 in a large cluster.

Boxes at strengths 1e-2, 1e-4 and 1e-6 were added, without a vote (`box SEED weak`).

## D3. Zeros of the flux below D0

E3 asks for one zero. Where the flux is below D0 (about 20 of 625 points in each box) its value inside that range is not fixed and not felt, as section 3, point 2, says. A trace of energy (1e-6 D^2/2) gives it a value so that a computer can work with it. So the block of flux and potential has very small singular values there (4e-6 of the largest), and they belong to this. The line of E3 is read on the clock's rate and the helper, with flux and potential solved for.

## D4. The dented energy (about 21:55 EST)

With the dent the search inside has no single lowest flux to find and wandered for minutes. It was capped at 25 steps, and at 12 for the clock's rate. In each of the three boxes at least two starts then end without an answer, where the energy on record needs 3 or 4 steps from the same starts. That is what the page asks to see. It does not show two clean answers side by side.

Termination line: OWH14 departures; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
