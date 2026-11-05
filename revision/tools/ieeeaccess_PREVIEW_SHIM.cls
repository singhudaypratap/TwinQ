% PREVIEW-ONLY SHIM -- NOT the official IEEE Access class.
% Provides the macros used by the manuscript so it can be test-compiled
% with TeX Live's IEEEtran. Final files must be compiled with the official
% IEEE Access template (ieeeaccess.cls from IEEE).
\NeedsTeXFormat{LaTeX2e}
\ProvidesClass{ieeeaccess}[2026/11/05 preview shim]
\LoadClass[journal]{IEEEtran}
\RequirePackage{xcolor}
\DeclareSymbolFont{NewLetters}{OML}{cmm}{m}{it}
\newcommand{\history}[1]{}
\providecommand{\doi}[1]{}
\newcommand{\authorrefmark}[1]{\textsuperscript{#1}}
\makeatletter
\gdef\@accaddr{}
\def\address[#1]#2{\g@addto@macro\@accaddr{\noindent\textsuperscript{#1}#2\par}}
\gdef\@acctfoot{}
\newcommand{\tfootnote}[1]{\gdef\@acctfoot{#1}}
\gdef\@acccorr{}
\newcommand{\corresp}[1]{\gdef\@acccorr{#1}}
\newcommand{\headeretal}{et al.}
\newcommand{\EOD}{}
\newlength{\titlepgskip}
\let\acc@oldmaketitle\maketitle
\renewcommand{\maketitle}{\acc@oldmaketitle{\footnotesize\@accaddr\par\@acccorr\par\@acctfoot\par}\vspace{6pt}}
\newenvironment{keywords}{\noindent\textbf{Index Terms---}}{\par}
\makeatother
