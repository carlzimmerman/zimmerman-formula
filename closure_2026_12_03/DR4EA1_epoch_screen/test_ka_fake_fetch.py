import os, time, pathlib
d = pathlib.Path(os.environ["EA1_KA_DATA"])
(d / "FETCH_STATE").write_text("RUNNING\n")
seq = (d / "seq").read_text().splitlines()
nxt, rest = seq[0], seq[1:]
(d / "seq").write_text("\n".join(rest) + "\n")
time.sleep(int(os.environ.get("KA_FAKE_LIFE", "12")))
(d / "FETCH_STATE").write_text(nxt + "\n")
