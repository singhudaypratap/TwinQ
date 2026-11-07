#!/usr/bin/env python3
"""Build the highlighted (yellow = added, red strike = deleted) LaTeX files
from the v19 originals and the revised files using latexdiff.
Subscripted symbols such as T\\textsubscript{4} are replaced by atomic
macros before diffing (identical rendering) so latexdiff cannot split them.
usage: make_highlighted.py <manuscript_dir> <out_dir> <preamble.tex>"""
import re, subprocess, sys, itertools, string
from pathlib import Path
src, out, pre = map(Path, sys.argv[1:4])
pat = re.compile(r"([A-Za-z]?)\\textsubscript\{([^{}]*)\}")
names = ("dsub" + "".join(p) for p in itertools.product(string.ascii_letters, repeat=3))
for f in ["MAIN", "SUPPLEMENTARY"]:
    old = (src/f"T2n_Manuscript_{f}_v19_original.tex").read_text()
    new = (src/f"T2n_Manuscript_{f}.tex").read_text()
    fix = lambda t: t.replace("($-$$\\pi$, $\\pi${]}", "$(-\\pi, \\pi]$").replace("$$", "")  # merge touching inline math; no display $$ in these files
    old, new = fix(old), fix(new)
    # references removed in the revision (no verified published version): drop them from deleted text
    def dropref(m):
        keys = [k for k in m.group(1).split(",") if k.strip() not in ("b15", "b17")]
        return ("\\cite{" + ",".join(keys) + "}") if keys else ""
    old = re.sub(r"~?\\cite\{([^}]*)\}", dropref, old)
    table = {}
    def sub(m):
        k = m.group(0)
        if k not in table: table[k] = next(names)
        return "\\" + table[k] + "{}"
    old2, new2 = pat.sub(sub, old), pat.sub(sub, new)
    defs = "".join("\\newcommand{\\%s}{%s}\n" % (v, k) for k, v in table.items())
    old2 = old2.replace("\\begin{document}", defs + "\\begin{document}", 1)
    new2 = new2.replace("\\begin{document}", defs + "\\begin{document}", 1)
    (out/"_old.tex").write_text(old2); (out/"_new.tex").write_text(new2)
    r = subprocess.run(["latexdiff", f"--preamble={pre}", "--math-markup=whole", "--graphics-markup=none",
                        "--config=PICTUREENV=(?:picture|DIFnomarkup|tabular|tabularx|tabular\\*|algorithmic|algorithm|thebibliography)[\\w\\d*@]*",
                        "--append-safecmd=seqsplit,url,texttt,emph", "--exclude-textcmd=section,subsection,subsubsection,caption,paragraph", str(out/"_old.tex"), str(out/"_new.tex")],
                       capture_output=True, text=True)
    (out/f"T2n_Manuscript_{f}_HIGHLIGHTED.tex").write_text(r.stdout)
    (out/"_old.tex").unlink(); (out/"_new.tex").unlink()
    print(f, "latexdiff rc", r.returncode, "macros", len(table))
