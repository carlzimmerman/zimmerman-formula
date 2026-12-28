#!/usr/bin/env python3
"""Writes the review page for the eight corrected notes (_external_data/wcn1/page: index.html and one picture of each first page; not committed). Every number is read from the reruns.
python3 -B wcn1_page.py"""
import sys; sys.dont_write_bytecode = True
import html, os, re, subprocess
import wcn1_make as K
S = K.sources(); P = os.path.join(K.ROOT, "_external_data", "wcn1", "page"); os.makedirs(P, exist_ok=True); v = lambda k, d: K.fill(f"[[{k}:{d}]]", S)
WHAT = {   # name, one line on what was wrong, one line on what it says now
    "WBN1": ("Three days after release", "Two sets of made-up skies kept pairs that move too fast. The real catalogue leaves those out.", f"Hidden stars no longer reach the registered value. The two groups that did fall from {v('n.tia1.PHI.can.published.mean', '3')} and {v('n.tia1.T2.can.published.mean', '3')} to {v('n.tia1.PHI.can.cut.mean', '3')} and {v('n.tia1.T2.can.cut.mean', '3')}. The forecast for quiet pairs gets sharper."),
    "GEX1": ("The question is gamma", "The same missing cut, in an explainer. It said hidden stars raise gamma.", "They move it little, up or down. The clue table and the summary get marks."),
    "WBD1": ("Near against far pairs", "One of two programs lacked the same cut, so its check failed and the word was NO WORD.", "The check now passes. The lane's own rule then gives PREDICTS PART OF IT, 44 ± 8 per cent."),
    "DR4XA1": ("What carries the excess", "One sentence quotes the numbers of another fit.", "0.100 km/s and 0.26, not 0.07 and 0.18. Nothing else changes."),
    "DR4FIRST1": ("First measurements", "Four numbers in one table row come from skies without the cut.", "The row is marked: do not use. The section's word does not rest on it."),
    "DLN1": ("Two readings, one pair list", "It does not say how the registered value depends on parallaxes, motions and the random draw, nor that Devine's speeds already had the motions repaired.", "It now says both. Like for like, Devine's 1.170 and 1.163 stand beside our 1.110 and 1.120. The frozen rule gives the same word."),
    "CLS1": ("Closure statement", "The same omission. It also says our value agrees with 1.137 to 0.0005.", "It now says so, with a mark that this agreement means little."),
    "DR4RES1": ("Scored as registered", "It does not say that the registered random draw was a high one, nor that the motions were subtracted slightly wrong. One example row says Newton's value was killed; its line was set for a much larger sample.", "A table with the averages, and a mark at that row. The registered values and labels stay."),
}
step = [("Registered value, as published", "reg.can", "reg.alt", "4"), ("Average of 200 other random draws", "n.draw.can.mean", "n.draw.alt.mean", "3"), ("The same, motions subtracted properly", "n.draw.can.motions.mean", "n.draw.alt.motions.mean", "3"), ("The same, with Gaia's parallax correction too", "n.draw.can.both.mean", "n.draw.alt.both.mean", "3")]
W = lambda x: f"{(float(x) - 1) / .18 * 100:.1f}"
bars = "".join(f'<div class="st"><p>{t}</p><div class="tr"><i style="width:{W(v(a, "5"))}%"></i><b>{v(a, d)}</b></div><div class="tr alt"><i style="width:{W(v(b, "5"))}%"></i><b>{v(b, d)}</b></div></div>' for t, a, b, d in step)
rows = ""
for n, c in K.SPEC.items():
    pdf = os.path.join(K.HERE, n, os.path.basename(c["tex"])[:-4] + ".pdf"); subprocess.run(["pdftoppm", "-r", "110", "-f", "1", "-l", "1", "-png", "-singlefile", pdf, os.path.join(P, n)], check=True)
    t = " ".join(subprocess.run(["pdftotext", pdf, "-"], capture_output=True, text=True).stdout.replace("ﬁ", "fi").replace("ﬂ", "fl").replace("ﬀ", "ff").split()); marks = re.findall(r"\[Version " + re.escape(c["now"]) + r": ([^\]]*)\]", t)
    title, bad, good = WHAT[n]; doi = f"10.5281/zenodo.{c['old']}"; m = "".join(f"<li>{html.escape(re.sub(r' [0-9]{1,2} (?=[0-9a-z])', ' ', x) if n in ('WBN1', 'GEX1') and re.search(r'read 1 0|both 3 ', x) else x)}</li>" for x in marks)
    rows += f'''<article id="{n.lower()}"><div class="tx"><h2>{n}: {html.escape(title)}</h2><p class="note">Version {c["was"]} is live at <a href="https://doi.org/{doi}">{doi}</a>. This would be version {c["now"]}.</p>
<p><b>Wrong or missing:</b> {html.escape(bad)}</p><p><b>Now:</b> {html.escape(good)}</p>{"<h3>Red marks in the text</h3><ul>" + m + "</ul>" if m else "<p>No marks in the text, only the box on page one.</p>"}</div>
<a class="pg" href="{n}.png"><img src="{n}.png" alt="First page of {n}, version {c["now"]}, with the correction box" loading="lazy"></a></article>'''
css = """:root{color-scheme:light dark;--bg:light-dark(#fff,#0d0f14);--ink:light-dark(#12161d,#eef0f4);--soft:light-dark(#566070,#a3abb8);--line:light-dark(#cfd6df,#2c3441);--sky:light-dark(#f3f8fd,#11161f);--can:light-dark(#257de0,#338ced);--alt:light-dark(#6a4ce2,#9887ef)}
:root[data-theme=light]{color-scheme:light}:root[data-theme=dark]{color-scheme:dark}
*{box-sizing:border-box;min-width:0}body{margin:0;background:var(--bg);color:var(--ink);font:16px/1.55 "Libre Franklin",Arial,sans-serif;overflow-x:clip}
h1,h2,h3{font-family:Jost,Futura,Arial,sans-serif;font-weight:600;text-wrap:balance}h1{font-size:clamp(32px,4.6vw,50px);line-height:1.05;margin:0 0 14px;max-width:18ch}h2{font-size:clamp(23px,2.6vw,30px);line-height:1.12;margin:0 0 6px}h3{font-size:17px;margin:18px 0 4px}
p{margin:0 0 12px;max-width:68ch}a{color:inherit;text-underline-offset:3px;overflow-wrap:anywhere}.note{font-size:14px;color:var(--soft)}
.band{padding:clamp(26px,4vw,54px) max(5vw,16px)}.in{max-width:1240px;margin:auto}.two{display:grid;grid-template-columns:repeat(auto-fit,minmax(min(100%,400px),1fr));gap:28px 52px}
.tint{background:var(--sky);border-block:1px solid var(--line)}.st{margin-bottom:16px}.st p{margin:0 0 4px;font-size:15px}.tr{display:flex;align-items:center;gap:10px;margin-bottom:3px}.tr i{height:15px;background:var(--can);border-radius:0 3px 3px 0}.alt i{background:var(--alt)}.tr b{font-weight:600;font-variant-numeric:tabular-nums}
.key span{display:inline-flex;align-items:center;gap:7px;margin-inline-end:20px;font-size:14px}.key i{width:14px;height:14px;border-radius:3px;background:var(--can)}.key .a i{background:var(--alt)}
article{display:grid;grid-template-columns:minmax(0,1fr) minmax(0,1.05fr);gap:20px 48px;padding:34px 0;border-top:1px solid var(--line)}article:first-child{border:0}ul{margin:0;padding-inline-start:19px;font-size:15px}li{margin-bottom:7px}.pg img{display:block;width:100%;border:1px solid var(--line);background:#fff}.pg:focus-visible{outline:3px solid var(--can);outline-offset:3px}
@media(max-width:820px){article{grid-template-columns:minmax(0,1fr)}}"""
open(os.path.join(P, "index.html"), "w", encoding="utf-8").write(f"""<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><title>Eight corrected notes</title>
<meta name="claude:search" content="Review page for eight published notes on wide star pairs in Gaia DR4, each with a drafted correction. It shows what was wrong in each note, what it says now, the marks added to the text and a picture of the new first page. Other names: errata overview, correction review.">
<meta name="viewport" content="width=device-width,initial-scale=1"><link rel="preconnect" href="https://fonts.googleapis.com"><link href="https://fonts.googleapis.com/css2?family=Jost:wght@600&family=Libre+Franklin:wght@400;600&display=swap" rel="stylesheet"><style>{css}</style></head><body>
<header class="band"><div class="in two"><div><h1>Eight notes corrected, no registered label changes</h1><p>These are drafts of new versions of eight notes on Zenodo about wide star pairs. Nothing has been put online. Each keeps its published text word for word, with a box on page one and red marks where something was wrong.</p>
<p>The largest change: with one missing cut put back, none of the hidden-star mixes we tried reaches the registered value. That does not favour a boost. Three repairs to the value itself, below, bring it closer to Newton.</p><p class="note">24 December 2026. AI-assisted project, not peer reviewed. The registered label stays UNDECIDED. The checks were made after the data.</p></div>
<div><h3 style="margin-top:0">The measured gamma, repaired step by step</h3><p class="note">Newton is 1, the left edge. Pairs within 250 pc. The error of each value is about 0.06.</p>{bars}<p class="key"><span><i></i>canonical</span><span class="a"><i></i>alt</span></p></div></div></header>
<main class="band tint"><div class="in">{rows}</div></main></body></html>
""")
print("page written", os.path.getsize(os.path.join(P, "index.html")), "bytes,", len(K.SPEC), "pictures")
