# WBM16, addendum A: what the blind second program found in the rules, before any comparison star was read

2026-12-25. **Information only: adopts nothing, moves no gate word.** kappa = 1/2, 5.41 and L* are FITTED; footings never pooled. The fetch still says RUNNING; no position of a field star, control, gone pair or late pair has been opened by either program.

**The rules, the words and the 28 checked files of the reading stay as they are.** This file says which numbers of the rules are known to lean, and which numbers will be printed beside them. All of it was fixed on made-up stars and on data read before.

The second program (`second_program/`, its `NOTES.md`) was written from the rules alone. It lists 17 places where they are open or faulty. Those that matter:

## 1. H of the rules reads low

The rules give each gone star the share of its teachers that bends, whatever the speed of its pair. But a fast pair is fast because of its hidden star, so on the same list a star in a fast pair bends more often than one in a slow pair.

**My own test had missed it:** its made-up acceleration list held bending stars only, and then nothing can lean. With straight stars on the lists (`wbm16_speed.py test`, 40 skies, true H = 1):

| acceleration list | H by the rules | speed told |
|---|---|---|
| all bend | 0.995 | 1.030 |
| 0.94 bend | 0.960 | 1.029 |
| 0.81 bend | 0.883 | 1.030 |
| 0.95 bend, and fast pairs on the smaller lists too | 0.914 | 1.032 |

Errors 0.002 to 0.005. The second program, whose made-up lists hold more straight stars, finds 0.79 by the rules and 1.00 with the speed told.

**Beside H will stand "H with the speed told":** the share of straight stars among gone fast pairs is taken from how often straight kept pairs are fast. It leans 0.00 to 0.03 high in the tests.

**Said openly: this number hardly needs the new stars.** It hangs on lists and speeds that are read already. With the old skies it is **0.63 +- 0.08** (counting only) whatever the teachers show, where the rules' H would be 0.48 to 0.55 (`wbm16_speed_foretell.out`). The reading can move it only through R of the new skies. So it is no blind result, and no word hangs on H.

## 2. The chance per star reads high

The rules take TURNS' steps times c over TURNS on the halves. I had tested c, not this number. Six made-up skies each (`wbm16_star.out`):

| noise | true | by the rules | by MATCHED's steps |
|---|---|---|---|
| rough | 0.0039 | 0.0051, lean +0.0012 +- 0.0004 | 0.0037, lean -0.0002 +- 0.0004 |
| smooth | 0.0006 | 0.0013, lean +0.0007 +- 0.0002 | 0.0011, lean +0.0004 +- 0.0001 |

The error of one reading is about 0.001; one of the twelve was 3 errors off. The second program finds the same on rough noise (1.5 times too high) and little on smooth.
G5 was tested on c in both programs and passes there. For the chance per star it holds only roughly. That number is used in part 2 and in two shown items, in no word. **Part 2 will be printed a second time with MATCHED's steps.** On smooth noise that still reads high.

## 3. Smaller things

- **"142 gone stars fetched" is wrong: it is 123,** of them 60 on lists of kinds 1 to 4. Both programs use the stars themselves, not the number.
- **G4 is a weak gate:** the link between bend and RUWE is fitted on the field and then tested on the field. In the second program's dry run it still failed, on 7 stars.
- **Part 1 can hardly give more than CANNOT TELL:** the two recipes lie too close together on halves. The number c is what counts.
- On halves, chance does not give z = 0 exactly, but 0.05 to 0.1. The first program lets both recipes through the same sum, and c came back in its tests (off by +4.2 +- 1.7 and -3.2 +- 2.0 half-stars, error 10 to 13). The second divides it out and prints the plain sum beside.
- For its test of part 1 the second program also changed how the true number is counted (over the middles of the set with its hidden stars, as the first program does it). Its first version leaned 18 to 23 per cent low, with the other count and without its two mends. All of that was before any new star.

## Was it blind?

I went through the writer's own log. It opened no program, output or departures of the first program, apart from the star lists (`wbm16_who.out`), which it may use. Once it searched the output files of other jobs by mistake; one line came back, a public page of ESA. **It counts as blind.** Both programs still draw hidden stars from the same record, as the rules say.

## When

After DONE and after the waiter's reading: `python3 -B wbm16_speed.py read` (H beside, part 2 beside), then `second_program/second_run.sh`, once. The step was tried on WBM15's stars with made-up lists; those numbers mean nothing.
