\usepackage{amsmath}                 % math stuff
\usepackage{amssymb}                 % more math stuff
\usepackage{graphicx}                % including figures
\usepackage[lofdepth]{subfig}        % subfigures
\usepackage[left=1.0in,right=1.0in,%
  top=1.0in,bottom=1.0in]{geometry}  % margin control
\usepackage[toc,page]{appendix}      % appendix stuff
\usepackage{times}                   % Times New Roman font
\usepackage{color}                   % colored text
\usepackage{float}                   % allows for [H] option with figure placing
\usepackage[square, numbers]{natbib} % nicer citing
\usepackage{indentfirst}             % indents first paragraph of every section
\usepackage{setspace}                % manual line spacing control
\usepackage{fancyhdr}                % these 5 lines are for header/footer:
\fancypagestyle{plain}{
\fancyhead[R]{\thepage}\fancyhead[L]{}\fancyfoot[C]{}
\renewcommand{\headrulewidth}{0pt}}
\pagestyle{plain}
\setlength{\headheight}{15pt}
\usepackage{titlesec}                % these 4 lines are for formatting chapter titles:
\titleformat{\chapter}[display]
{\normalfont\Huge\bfseries\centering}
{\vspace{8ex}\chaptertitlename\ \thechapter}{20pt}{\Huge}
\usepackage{thmtools,thm-restate}
\usepackage{bbm}
\usepackage{amsthm}
\newtheorem{theorem}{Theorem}
\newtheorem{corollary}{Corollary}[theorem]
\newtheorem{lemma}[theorem]{Lemma}
\newtheorem{remark}{Remark}
\newtheorem{property}{Property}
\newtheorem{fact}{Fact}
\usepackage{comment}
\usepackage{multirow}
\usepackage{booktabs}
\usepackage{tabulary}
\usepackage{multicol}
\usepackage{mathrsfs}  % for \mathscr
\usepackage{mfirstuc}
\usepackage{hyperref}
\usepackage{cleveref}
\usepackage{bbm}
\usepackage{enumitem}
\usepackage{amsfonts}
\usepackage{xspace}

\newcommand{\setof}[2]{\{#1\;:\;#2\}}
\newcommand{\suchthat}{\text{ s.~t.~}\xspace}
\newcommand{\kmer}{$k$-mer\xspace}
\newcommand{\kspan}{$k$-span\xspace}
\newcommand{\prefixkspec}{\text{$psp^k$}\xspace}
\newcommand{\kspec}{\text{$sp^k$}\xspace}
\newcommand{\tkspec}{\text{$sp^{2k}$}\xspace}
\newcommand{\kmers}{$k$-mers\xspace}
\newcommand{\mut}{\text{${\mathcal M}_r$ }\xspace}
\newcommand{\uni}{\text{${\mathcal U}_n$}\xspace}
\newcommand{\hd}{\text{HD}\xspace}
\newcommand{\Katie}[1]{\textcolor{red}{[KT: #1]}}
\newcommand{\haonan}[1]{\textcolor{blue}{[HW: #1]}}

# Pairwise Hamming Distance Profile Tool
## Abstract
## Introduction
### Preliminaries
Let $\Sigma = \{A, T, C, G\}$ denote the alphabet, and let $\Sigma^k$ be the set of all $k$-mers of length $k$. For two $k$-mers $\tau, \gamma \in \Sigma^k$, the Hamming distance between them, denoted by $hd(\tau, \gamma)$, is defined as the number of positions at which they differ:
$$hd(\tau, \gamma) = \sum_{i=0}^{k-1} I[\tau_i \neq \gamma_i],$$
where $I[\cdot]$ is the indicator function. Throughout the wiki, we assume access to a hash function $h : \Sigma^k \rightarrow [0,1]$ that maps each $k$-mer uniformly at random to the unit interval.

We define our problem formally as follows. Let $M \subseteq \Sigma^k$ be a set of distinct $k$-mers, and let $occ: M \rightarrow \mathbb{N}$ denote the number of counts of each $k$-mer. Our goal is to compute the Hamming distance profile $C = (c_1, \ldots, c_k)$, where $c_i$ denotes the total number of unordered pairs of $k$-mers at Hamming distance $i$, weighted by their occurrence counts. Formally,  
$$c_i = \frac{1}{2} \sum_{\tau \in M} \sum_{\gamma \in M}$$  
$$I[hd(\tau, \gamma) = i] \cdot occ(\tau)\, occ(\gamma)$$.  
In the following, we will consider estimating the profile by using the sketch techniques and denote the corresponding estimates by $\hat{C} = (\hat{c}_1, \ldots, \hat{c}_k)$.

In many applications, only highly similar $k$-mers are of interest. In such cases, the problem reduces to computing $c_1$, the number of pairs at Hamming distance one, defined analogously by restricting the summation to pairs with $hd(\tau, \gamma) = 1$.
## Methods
## Experiments
