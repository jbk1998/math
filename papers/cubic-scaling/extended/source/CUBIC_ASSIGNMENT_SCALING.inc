\documentclass[11pt,a4paper]{amsart}
\usepackage[margin=2.6cm]{geometry}
\usepackage{amsmath,amssymb,amsthm,mathtools}
\usepackage{enumitem}
\usepackage{booktabs}
\ifdefined\WithSupplement\usepackage{graphicx}\fi
\usepackage{xcolor}
\usepackage[colorlinks=true,linkcolor=blue!60!black,citecolor=green!40!black,urlcolor=blue!60!black]{hyperref}
\usepackage{microtype}

\numberwithin{equation}{section}
\theoremstyle{plain}
\newtheorem{theorem}{Theorem}[section]
\newtheorem{proposition}[theorem]{Proposition}
\newtheorem{lemma}[theorem]{Lemma}
\newtheorem{corollary}[theorem]{Corollary}
\theoremstyle{definition}
\newtheorem{definition}[theorem]{Definition}
\newtheorem{remark}[theorem]{Remark}
\newtheorem{convention}[theorem]{Convention}

\newcommand{\eu}{\mathrm{e}}
\newcommand{\E}{\mathbb{E}}
\newcommand{\Pro}{\Pr}
\newcommand{\N}{\mathbb{N}}
\newcommand{\R}{\mathbb{R}}
\newcommand{\one}{\mathbf{1}}
\newcommand{\cyc}{\mathcal{C}}
\newcommand{\rh}{\mathcal{H}}
\newcommand{\A}{\mathbf{A}}
\newcommand{\B}{\mathbf{B}}
\newcommand{\Gset}{\mathcal{G}}
\newcommand{\low}{\mathrm{low}}
\newcommand{\rf}{\mathrm{rf}}
\newcommand{\Cupc}{C_{\mathrm{up}}}
\newcommand{\csup}{c_{\mathrm{sup}}}
\newcommand{\clo}{c_{\mathrm{lo}}}
\newcommand{\Ch}{C_{\mathrm{h}}}
\newcommand{\Hd}{\mathrm{Hd}}
\newcommand{\Bu}{\mathrm{Bu}}
\newcommand{\In}{\mathrm{In}}
\newcommand{\Sp}{\mathrm{Sp}}
\newcommand{\height}{\operatorname{ht}}
\newcommand{\Exp}{\operatorname{Exp}}
\newcommand{\Gam}{\operatorname{Gamma}}
\newcommand{\Var}{\operatorname{Var}}
\newcommand{\Unif}{\operatorname{Unif}}
\newcommand{\parent}{\operatorname{par}}
\newcommand{\Dmov}{D_{\mathrm{mov}}}
\newcommand{\Nbig}{N_{\mathrm{big}}}
\newcommand{\st}{\mathrm{st}}

\title{Cubic scaling and the square-root transition in random assignment}
\author{Jack Kenter}
\address{Independent Researcher}
\email{jackkenter.research@gmail.com}
\ifdefined\WithSupplement
\date{20 December 2026. Extended preprint with technical supplement. Not peer-reviewed.}
\hypersetup{pdfsubject={Extended preprint with technical supplement}}
\else
\date{20 December 2026. Preprint, not peer-reviewed.}
\hypersetup{pdfsubject={Research preprint in probability and combinatorial optimization}}
\fi
\subjclass[2020]{Primary 60C05; Secondary 05C80, 90C27}
\keywords{random assignment problem, near-optimal solutions, exponential costs, essential uniqueness, random mappings}
\hypersetup{pdftitle={Cubic scaling and the square-root transition in random assignment},pdfauthor={Jack Kenter}}

\newcommand{\PP}{\mathbb P}
\newcommand{\ind}{\mathbf 1}
\newcommand{\dd}{\,{\rm d}}
\newcommand{\pl}[1]{\left(#1\right)_+}
\newcommand{\eps}{\varepsilon}
\newcommand{\Law}{\mathcal L}
\newcommand{\Pwi}{\mathrm{PWIT}}
\newtheorem{prop}[theorem]{Proposition}
\setlength{\emergencystretch}{1.7em}
\begin{document}

\input{parts/introduction}
\input{parts/preliminaries}
\input{parts/chart}
\input{parts/lower}
\input{parts/upper}
\input{parts/response}
\input{parts/tails}
\input{parts/gap}
\input{parts/profile}
\input{parts/fields}
\input{parts/asymptotic}
\input{parts/window}
\input{parts/crossover}
\input{parts/forecasts}
\input{parts/literature}
\section*{Computational scope}
In the reproducibility package, \texttt{paper/checks/} contains
\texttt{enclose.py} for Section~\ref{sec:enclose} and
\texttt{critical.py} for the gap and separation bounds in
Section~\ref{sec:crt-new} and Appendix M of the extended edition,
respectively. The package also provides selected finite checks
and the data and programs for both experiments. Neither the
simulations nor the supplementary theorems enter the proofs of the
main article.
\section*{AI-assistance disclosure}
The author directed the research. Large language models contributed
substantially to mathematical exploration, proof development, computation,
writing and adversarial review. Several arguments, including the comparison
at the collision scale, originated in model-generated proof proposals.
The manuscript has not undergone independent human peer review.

\ifdefined\WithSupplement
\clearpage
\section*{Supplementary results}
The main article is self-contained with respect to these additional
results. All its proofs precede this supplement.
For direct finite bounds, a conditional budget certificate or the separate $1980$ construction, see
Section~\ref{sec:more}. The local approximation in Section~\ref{sec:rates}
is used in Section~\ref{sec:undirected-new} for undirected matching.
Section~\ref{sec:complete} supplies the common limiting profile, and
Section~\ref{sec:unique-new} studies uniqueness and stability.
Appendices A--K develop the separate conditional height proof and
its numerical checks. Appendices L--O give two experiments, the mark
at the first tie and the joint law of the scaled increments.
Appendix P counts separated alternatives and bounds the cost of
restricting the number of changes from above.
\input{parts/direct}
\input{parts/refinement}
\input{parts/rates}
\input{parts/general}
\input{parts/endogeny}
\input{parts/undirected}
\input{parts/height_supplement}
\input{parts/experiment}
\input{parts/first_mark}
\input{parts/joint}
\input{parts/budget}
\input{parts/packing}
\fi
\bibliographystyle{amsplain}
\bibliography{references}

\end{document}
