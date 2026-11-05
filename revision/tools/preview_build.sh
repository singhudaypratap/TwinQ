#!/bin/bash
# usage: build.sh <srcdir> <texname>  -- preview compile with shim class
B=/tmp/claude-0/-home-user-TwinQ/58694496-953c-54a0-9917-d14941675752/scratchpad/build
W=$B/work_$2; rm -rf $W; mkdir -p $W; cp -r $1/* $W/; cp $B/ieeeaccess.cls $W/; cd $W
# preview only: IEEEtran needs \maketitle before the abstract
python3 - "$2.tex" <<'PY'
import sys,re
p=sys.argv[1]; s=open(p).read()
if "\\begin{abstract}" in s:
    s=s.replace("\\begin{abstract}","\\maketitle\\begin{abstract}",1)
    i=s.index("\\end{keywords}"); j=s.find("\\maketitle",i)
    if j>0: s=s[:j]+"%"+s[j:]
open(p,'w').write(s)
PY
for i in 1 2 3; do pdflatex -interaction=nonstopmode $2.tex > build.log 2>&1; done
grep -E "^!" -A3 $2.log | head -20
grep -E "Warning.*undefined" $2.log | head
grep -c "Overfull \\\\hbox" $2.log
pdfinfo $2.pdf | grep Pages
