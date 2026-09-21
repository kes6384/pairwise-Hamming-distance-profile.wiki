# Pairwise Hamming Distance Profile Tool
## Abstract
## Introduction
### Preliminaries
Let $\Sigma = \{A, T, C, G\}$ denote the alphabet, and let $\Sigma^k$ be the set of all $k$-mers of length $k$. For two $k$-mers $\tau, \gamma \in \Sigma^k$, the Hamming distance between them, denoted by hd $( \tau , \gamma )$, is defined as the number of positions at which they differ:
\[
hd(\tau, \gamma) = \sum_{i=0}^{k-1} \mathbbm{1}[\tau_i \neq \gamma_i],
\]
where $\mathbbm{1}[\cdot]$ is the indicator function. Throughout the paper, we assume access to a hash function $h : \Sigma^k \rightarrow [0,1]$ that maps each $k$-mer uniformly at random to the unit interval.

We define our problem formally as follows. Let $M \subseteq \Sigma^k$ be a set of distinct $k$-mers, and let $occ: M \rightarrow \mathbb{N}$ denote the number of counts of each $k$-mer. Our goal is to compute the Hamming distance profile $C = (c_1, \ldots, c_k)$, where $c_i$ denotes the total number of unordered pairs of $k$-mers at Hamming distance $i$, weighted by their occurrence counts. Formally,
\begin{equation}
    c_i = \frac{1}{2} \sum_{\tau \in M} \sum_{\gamma \in M}
    \mathbbm{1}[hd(\tau, \gamma) = i] \cdot occ(\tau)\, occ(\gamma).
    \label{eq:kathryn}
\end{equation}
In the following, we will consider estimating the profile by using the sketch techniques and denote the corresponding estimates by $\hat{C} = (\hat{c}_1, \ldots, \hat{c}_k)$.

In many applications, only highly similar $k$-mers are of interest. In such cases, the problem reduces to computing $c_1$, the number of pairs at Hamming distance one, defined analogously by restricting the summation to pairs with HD$(\tau, \gamma) = 1$.
## Methods
## Experiments
