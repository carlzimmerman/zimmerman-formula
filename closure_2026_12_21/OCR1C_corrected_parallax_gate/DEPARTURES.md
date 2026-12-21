# OCR1C DEPARTURES

- D1 (after the first run): `nofar` added, a post hoc curve that removes only stars beyond 100 kpc, to test the cause found by `ocr1c_who.py` and `ocr1c_m31.py`.
  The frozen CLEAN curve (5 sigma) was run first and is printed beside it.
- D2: `ocr1c_corrections.py` and `ocr1c_a0fit.py` are post hoc. They reread other lanes' printed numbers and change none of their files or words.
- D3: the criteria guessed the 8-9 kpc stars had distances "far too small"; most are Cepheids of other galaxies. The cause was not foreseen.
- D4: of 14,822 rows 848 have no bias value (two-parameter solutions). All gate stars have one (1.0000).
- D5: ocr1.py was not edited: its frozen outputs stay reproducible. Anyone reusing `cep_distance` must first drop stars beyond 100 kpc with `feh_mode="zero"`.
