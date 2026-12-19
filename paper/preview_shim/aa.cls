% Minimal stand-in for the A&A class (aa.cls), written for preview builds only.
% The real aa.cls (A&A package) was not available in the build environment.
% Layout is approximate; submit with the official class.
\NeedsTeXFormat{LaTeX2e}
\ProvidesClass{aa}[2026/12/19 preview shim]
\LoadClass[twocolumn,10pt,a4paper]{article}
\RequirePackage[a4paper,margin=1.6cm,columnsep=0.6cm]{geometry}
\RequirePackage[authoryear,round]{natbib}
\RequirePackage{xcolor}
\bibpunct{(}{)}{;}{a}{}{,}
\newcommand\journalname[1]{\def\aa@journal{#1}}
\journalname{A\&A}
\newcommand*\aa@manuscriptname{}
\newcommand*\aa@textidlineempty{}
\def\@subtitle{}\newcommand\subtitle[1]{\def\@subtitle{#1}}
\def\@institute{}\newcommand\institute[1]{\def\@institute{#1}}
\newcommand\inst[1]{\textsuperscript{#1}}
\newcommand\offprints[1]{}\newcommand\mail[1]{}
\long\def\@aaabs{}
\long\def\abstract#1#2#3#4#5{\long\def\@aaabs{\textbf{Context.} #1\par\textbf{Aims.} #2\par\textbf{Methods.} #3\par\textbf{Results.} #4\par\textbf{Conclusions.} #5}}
\def\@aakeys{}\newcommand\keywords[1]{\def\@aakeys{#1}}
\renewcommand\maketitle{\twocolumn[{%
  \begin{flushleft}
  {\footnotesize\aa@journal\ \aa@textidlineempty\hfill\@date\par}\vspace{1em}
  {\LARGE\bfseries\@title\par}\vspace{0.4em}
  \ifx\@subtitle\@empty\else{\large\@subtitle\par}\vspace{0.4em}\fi
  {\large\@author\par}\vspace{0.3em}
  {\footnotesize\textsuperscript{1}\,\@institute\par}\vspace{0.8em}
  \hrule\vspace{0.5em}
  {\small\setlength{\parskip}{3pt}\textbf{ABSTRACT}\par\@aaabs\par\vspace{0.4em}\textbf{Key words.} \@aakeys\par}
  \vspace{0.5em}\hrule\vspace{1.2em}
  \end{flushleft}}]}
\newcommand\nolinenumbers{}
\newcommand\linenumbers{}
\newcommand\tablefoot[1]{\par\vspace{2pt}{\footnotesize #1\par}}
\newcommand\tablefoottext[2]{}
\newcommand\ion[2]{#1\,{\small\uppercase{#2}}}
\newenvironment{acknowledgements}{\par\small\textit{Acknowledgements.}\ }{\par}
\renewenvironment{appendix}{\par\setcounter{section}{0}\renewcommand\thesection{\Alph{section}}}{}
\let\aa@bibstyle\bibliographystyle
\renewcommand\bibliographystyle[1]{}
\renewcommand\section{\@startsection{section}{1}{0pt}{-2ex plus -1ex}{1ex}{\normalfont\large\bfseries}}
\renewcommand\subsection{\@startsection{subsection}{2}{0pt}{-1.5ex plus -0.5ex}{0.6ex}{\normalfont\normalsize\bfseries}}
\renewcommand\paragraph{\@startsection{paragraph}{4}{0pt}{1ex plus 0.5ex}{-0.6em}{\normalfont\normalsize\itshape}}
\setcounter{secnumdepth}{3}
\def\@makecaption#1#2{\vskip 4pt{\small\textbf{#1.} #2\par}}
\renewcommand\figurename{Fig.}
\endinput
