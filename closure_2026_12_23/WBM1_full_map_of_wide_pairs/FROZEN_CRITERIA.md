# WBM1: every wide-pair lane checked again, on one map

2026-12-23. Written before any lane is checked again. Information only: adopts nothing, moves no gate word, changes no
registered label. kappa = 1/2, 5.41 and L* are FITTED. Canonical (a0 = 9.3603e-11) and alt (1.1303e-10) are never pooled.

**Question.** Which of our results on Gaia wide pairs still stand, which do not, and what do they say together?

## Part 1: the audit

Every lane in this repository that reads wide-pair data, or forecasts or registers such a reading, gets one row. A
lane's own words are read from its result page, and checked against its program and its output. Each row gets ONE word:

| word | when |
|---|---|
| STANDS | the numbers on the page match the output, and none of the faults below touches them |
| STANDS WITH A NOTE | they match, but one of the faults touches them and is too small to change the lane's word, or its size is not known |
| CORRECTED | a later page already replaced the word or the numbers; the later page is named |
| DOES NOT STAND | a fault changes the word, or the page does not match its output |
| NOT DATA | a forecast, a registration, a review or a theory page: it holds no reading of pairs |

Faults looked for in every lane: (F1) mock skies with hidden stars that lack the catalogue's cut on fast pairs;
(F2) Gaia's parallax offset left out where it matters; (F3) the same pairs counted twice as independent evidence;
(F4) the two footings pooled; (F5) the systematic error left out of a significance; (F6) a number replaced later but
still quoted; (F7) the direction split made in a mixed frame; (F8) a choice made after seeing the answer and not
said so; (F9) a sign or a unit; (F10) star numbers read as decimals.

## Part 2: the numbers again, from the star table

Two programs are written by helpers who are told the definitions and not the answers, and who read none of our programs or
results: one for the middle speeds, one for the whole spread. Agreement with the registered value: within 0.03 on the
same pairs, within 1 fit error on their own pairs. Outside that, the reason is found before anything is said.

## Part 3: both readings attacked

One helper looks only for ways in which Newton can look like a boost, one only for ways in which a boost can look like
Newton. A finding counts only if it names a mechanism, gives its size on our pairs in numbers, and I can reproduce it.

## Part 4: angles nobody took

New tests are chosen from the list of open angles by one rule: the test can separate Newton from the law by 2 errors or more on
made-up skies, or it can settle a named doubt. Each gets its own folder and its own rules before it is run.

## The joint word

After the audit, from the rows that hold a reading of the boost and that share no pairs with a better one:

- FAVOURS NEWTON or FAVOURS THE BOOST: the best single analysis lies within 2 errors of one and 3 or more from the
  other, on both footings, and the attack in part 3 finds nothing that moves it by 1 error.
- LEANS: the same with 2 instead of 3.
- CANNOT TELL: anything else.

The same pairs read in several ways are ONE measurement. Its error includes the spread between the ways.
FRAGILE is added if any reasonable single choice changes the word. A boost here would not show that our theory is
right (form B predicts Newton for wide pairs), and Newton would not be a win for it.

Seen before writing this: every earlier result, among them WBJ1 to WBJ6. My guess: CANNOT TELL.
