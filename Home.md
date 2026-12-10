# Pairwise Hamming Distance Profile Tool

## Abstract

## Introduction

With this tool, we study the problem of efficiently estimating the Hamming distance profile over all pairs of $k$-mers with counts, where the goal is to determine the count of $k$-mer pairs at each distance $i$ for $i = 1, 2, \ldots, k$. Rather than computing distances for individual pairs, we focus on recovering the overall distribution. To this end, we have developed two algorithms for efficient Hamming distance profiling, including an exact and approximate approach. Our methods leverage sketching techniques to achieve substantial computational savings, with theoretical guarantees of an unbiased estimator. Additionally, our tool is compatible with multithreading, allowing for further computational savings.

We evaluate our methods against a naïve baseline that computes Hamming distances over all pairs of $k$-mers. We compare our sketch approach against this full-pairs baseline. Experimental results on subsequences from _Escherichia coli_ genomes demonstrate significant improvements in runtime and memory usage. In addition, we show that our sketch approach provides accurate and provably unbiased estimates of the Hamming distance profile across a range of sampling rates.

### Preliminaries

Let $\Sigma = \{A, T, C, G\}$ denote the alphabet, and let $\Sigma^k$ be the set of all $k$-mers of length $k$. For two $k$-mers $\tau, \gamma \in \Sigma^k$, the Hamming distance between them, denoted by $\text{HD}(\tau, \gamma)$, is defined as the number of positions at which they differ:

$$\text{HD}\left(\tau, \gamma\right) = \sum_{i=0}^{k-1} I \left[\tau_i \neq \gamma_i \right],$$

where $I[\cdot]$ is the indicator function. Throughout the wiki, we assume access to a hash function $h : \Sigma^k \rightarrow [0,1]$ that maps each $k$-mer uniformly at random to the unit interval.

We define our problem formally as follows. Let $M \subseteq \Sigma^k$ be a set of distinct $k$-mers, and let $occ: M \rightarrow \mathbb{N}$ denote the number of counts of each $k$-mer. Our goal is to compute the Hamming distance profile $C = (c_1, \ldots, c_k)$, where $c_i$ denotes the total number of unordered pairs of $k$-mers at Hamming distance $i$, weighted by their occurrence counts. Formally,  

$$c_i = \frac{1}{2} \sum_{\tau \in M} \sum_{\gamma \in M}$$

$$I\left[\text{HD}(\tau, \gamma) = i\right] \cdot occ(\tau)\, occ(\gamma)$$  

In the following, we will consider estimating the profile by using the sketch techniques and denote the corresponding estimates by $\hat{C} = (\hat{c}_1, \ldots, \hat{c}_k)$.

In many applications, only highly similar $k$-mers are of interest. In such cases, the problem reduces to computing $c_1$, the number of pairs at Hamming distance one, defined analogously by restricting the summation to pairs with $hd(\tau, \gamma) = 1$.

## Methods

### Pairwise Hamming Distance Calculation

We first describe an efficient procedure for computing the Hamming distance between two $k$-mers. Each nucleotide is encoded using two bits, i.e., $A=00$, $C=01$, $G=10$, and $T=11$, so that each $k$-mer can be represented as a $2k$-bit string. Given two encoded $k$-mers $\tau^b$ and $\gamma^b$, we use bitwise XOR ($\tau^b \oplus \gamma^b$) and bitwise OR ($\tau^b || \gamma^b$): 

$$
\sum_{i=0}^{k-1} {\left(\left(\tau_{i}^{b} \oplus \gamma_{i}^{b}\right)||\left(\tau_{i+1}^{b} \oplus \gamma_{i+1}^{b}\right)\right)}
$$

Intuitively, the XOR operation highlights mismatches between corresponding nucleotides: for each position, the resulting two-bit block is zero if and only if the nucleotides are identical. By examining each two-bit block and counting the number of non-zero blocks, we obtain the Hamming distance. To obtain a fast runtime in the tool, we achieve this by first creating two masks of each $k$-mer: one where all even-bits are set to zero (we will call these $\tau_{odd}$ and $\gamma_{odd}$), and one where all odd-bits are set to zero ($\tau_{even}$ and $\gamma_{even}$). This then allows us to compute $(\tau_{i}^{b} \oplus \gamma_{i}^{b})$ and $(\tau_{i+1}^{b} \oplus \gamma_{i+1}^{b})$ by computing $evens = (\tau_{even} \oplus \gamma_{even})$ and $odds = (\tau_{odd} \oplus \gamma_{odd})$. Then, to check if a two-bit block contained two matching bits, we compare $evens$ to $odds$ using bitwise OR ($result = (evens << 1) || odds$). We shift the bits of $evens$ to the left by one so that the bits of $evens$ and $odds$ align according to the two-bit block they originally belonged to. Finally, the algorithm returns the population count of $result$.

**Theorem 1.** _The above algorithm correctly computes the Hamming distance, i.e.,_ $\text{HD}(\tau,\gamma) = \sum_{i=0}^{k-1} y_i$.

_Proof._ Consider the two bits corresponding to the $i$-th nucleotide in $\tau^b$ and $\gamma^b$. The $i$-th nucleotides of $\tau^b$ and $\gamma^b$ are equal if and only if both of the bits are equal. Therefore, $\tau_i$ = $\gamma_i$ if and only if $\tau^b_i \neq \gamma^b_i$ or $\tau^b_{i+1} \neq \gamma^b_{i+1}$. Thus, $\tau_i$ = $\gamma_i$ if and only if $\tau^b_i \oplus \gamma^b_i || \tau^b_{i+1} \oplus \gamma^b_{i+1} = 1$. So, $\tau^b_i \oplus \gamma^b_i || \tau^b_{i+1} \oplus \gamma^b_{i+1}$ can be used as an indicator, which is equal to one if and only if the $i$-th nucleotides in $\tau$ and $\gamma$ are equivalent. Therefore, summing over all $i$ gives $\sum_{i=0}^{k-1}\left(\left(\tau_i^b \oplus \gamma_i^b\right) || \left(\tau_{i+1}^b \oplus \gamma_{i+1}^b\right)\right) = \text{HD}(\tau, \gamma)$. $\square$ 

### Estimation of Hamming Distance Profile

Computing the Hamming distance profile exactly requires enumerating all pairs of $k$-mers, which is computationally expensive. To address this, we propose a sampling-based approach that estimates the profile efficiently.

Given two sampling probabilities $\theta_1\in(0,1)$ and $\theta_2\in(0,1)$ and two hash functions $h_1$ and $h_2$, we construct two sketches by selecting $k$-mers $\tau$ such that $h_1(\tau) < \theta_1$ and $k$-mers $\gamma$ such that $h_2(\gamma) < \theta_2$. Intuitively, this corresponds to viewing all pairwise comparisons as a matrix and independently sampling a subset of rows and columns; only pairs that lie in the sampled rows and columns are considered. Importantly, these sketches can be constructed in a single pass over the $k$-mers, and only the sampled elements need to be stored, resulting in reduced memory usage.

Using these sketches, we estimate $c_i$ for $0 \le i \le k$ as follows:

$$
\begin{equation}
    \hat{c_i} = \begin{cases}
    \frac{1}{2 \cdot \theta_1 \cdot \theta_2} \sum_{\tau \in M} \sum_{\gamma \in M} I\left[\text{HD}(\tau, \gamma) = i\right] \cdot X^{\{\tau,\gamma\}} \cdot occ(\tau) \cdot occ(\gamma) \text{if $i > 0$} \\
    \frac{1}{2 \cdot \theta} \sum_{\tau \in M} \sum_{\gamma \in M} I\left[\text{HD}(\tau, \gamma) = i\right] \cdot X^{\{\tau,\gamma\}} \cdot occ(\tau) \cdot occ(\gamma) \text{if $i = 0$}
    \end{cases}
\end{equation}
$$

where:

$$
X^{\{\tau,\gamma\}} = 
\begin{cases}
1 & \text{if $h_1(\tau) < \theta_1$ and $h_2(\gamma) < \theta_2$} \\
0 & \text{otherwise}
\end{cases}
$$

**Theorem 2.** $\hat{c_i}$ _is an unbiased estimator of_ $c_i$ _when_ $i > 0$.

_Proof._ We know that when $i > 0$, $\mathbb{E}\left[\hat{c_i}\right] = \mathbb{E}\left[\frac{1}{2 \cdot \theta_1 \cdot \theta_2} \sum_{\tau \in M} \sum_{\gamma \in M}  I\left[\text{HD}(\tau, \gamma) = i\right] \cdot X^{\{\tau,\gamma\}} \cdot occ(\tau) \cdot occ(\gamma)\right]$. Using the linearity property of expectation,

$$
\mathbb{E}\left[\hat{c_i}\right] = \frac{1}{2 \cdot \theta_1 \cdot \theta_2}\sum_{\tau \in M}\sum_{\gamma \in M} I \left[\text{HD}(\tau, \gamma)=i\right] \cdot occ(\tau) \cdot occ(\gamma) \cdot \mathbb{E}\left[X^{\tau,\gamma}\right]
$$

Using the definition of $X$,

$$
\mathbb{E}\left[\hat{c_i}\right] = \frac{1}{2 \cdot \theta_1 \cdot \theta_2}\sum_{\tau \in M}\sum_{\gamma \in M} I \left[\text{HD}(\tau, \gamma)=i\right] \cdot occ(\tau) \cdot occ(\gamma) \cdot \left(1\cdot\left(\theta_1 \cdot \theta_2\right) + 0\right)
$$

Since $\theta_1$ and $\theta_2$ are constants, this further simplifies to

$$
\mathbb{E}\left[\hat{c_i}\right] = \frac{1}{2 \cdot \theta_1 \cdot \theta_2}\cdot(\theta_1\cdot\theta_2)\sum_{\tau \in M}\sum_{\gamma \in M} I \left[\text{HD}(\tau, \gamma)=i\right] \cdot occ(\tau) \cdot occ(\gamma)
$$

Thus,

$$
\mathbb{E}\left[\hat{c_i}\right] = \frac{1}{2} \cdot \sum_{\tau \in M}\sum_{\gamma \in M} I\left[\text{HD}(\tau, \gamma)=i\right] \cdot occ(\tau) \cdot occ(\gamma) = c_i
$$

Therefore, $\hat{c_i}$ is an unbiased estimator of $c_i$ when $i > 0$. $\square$

**Theorem 3.** $\hat{c_i}$ _is an unbiased estimator of_ $c_i$ _when_ $i = 0$.

_Proof._ We know that when $i = 0$, $\mathbb{E}\left[\hat{c_i}\right] = \mathbb{E}\left[\frac{1}{2 \cdot \theta} \sum_{\tau \in M} \sum_{\gamma \in M} I\left[\text{HD}(\tau, \gamma) = 0\right] \cdot X^{\{\tau,\gamma\}} \cdot occ(\tau) \cdot occ(\gamma)\right]$. Using the linearity property of expectation,

$$
\mathbb{E}\left[\hat{c_0}\right] = \frac{1}{2 \cdot \theta}\sum_{\tau \in M}\sum_{\gamma \in M} I \left[\text{HD}(\tau, \gamma)=0\right] \cdot occ(\tau) \cdot occ(\gamma) \cdot \mathbb{E}\left[X^{\tau,\gamma}\right]
$$

When $i = 0$, only the terms where $\tau=\gamma$ matter, since $\text{hd}(\tau,\gamma) = 0$ if and only if $\tau = \gamma$. So, all other terms will go to zero due to the indicator function. Thus, $X^{\{\tau,\gamma\}}=X^{\{\tau,\tau\}}$. Using the definition of $X$, then,

$$
\mathbb{E}\left[\hat{c_0}\right] = \frac{1}{2 \cdot \theta}\sum_{\tau \in M}\sum_{\gamma \in M} I \left[\text{HD}(\tau, \gamma)=0\right] \cdot occ(\tau) \cdot occ(\gamma) \cdot (1\cdot(\theta) + 0)
$$

Since $\theta$ is a constant, this further simplifies to

$$
\mathbb{E}\left[\hat{c_0}\right] = \frac{1}{2 \cdot \theta}\cdot(\theta)\sum_{\tau \in M}\sum_{\gamma \in M} I \left[\text{HD}(\tau, \gamma)=0\right] \cdot occ(\tau) \cdot occ(\gamma)
$$

Thus,

$$
\mathbb{E}\left[\hat{c_0}\right] = \frac{1}{2} \cdot \sum_{\tau \in M}\sum_{\gamma \in M} I\left[\text{HD}(\tau, \gamma)=0\right] \cdot occ(\tau) \cdot occ(\gamma) = c_0
$$

Therefore, $\hat{c_i}$ is an unbiased estimator of $c_i$ when $i = 0$. $\square$

The above sampling scheme also leads to significant computational savings. 
In the full profile setting, computing the Hamming distance profile requires evaluating all pairs of $k$-mers, resulting in $O\left(|M|^2 \cdot k\right)$ time. 

In contrast, under the sampling scheme, only a $\theta_1$ fraction of $k$-mers are selected as rows and a $\theta_2$ fraction as columns. As a result, the expected number of pairs evaluated is reduced to $\theta_1 \theta_2 |M|^2$, leading to an expected running time of $O\left(\theta_1 \theta_2 |M|^2 \cdot k\right)$. 

In addition, the sketches can be constructed in a single pass over the data in $O\left(|M|\right)$ time, and require only $O\left(\theta_1 |M| + \theta_2 |M|\right)$ space.

## Experiments

### Datasets

To test the runtime and memory usage of the tool, an assembled genome of the _E. coli_ 0.1288 strain and the human genome were used. The _E. coli_ genome dataset ASM30325v2 can be found and downloaded from the NIH here: [https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_000303255.2/](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_000303255.2/). It contains only A,C,T, and G characters (no N), and can be considered to not contain regions of high repetition. Thus, the sequence can be read and analyzed by the tool in its entirety, without the need to discard any invalid $k$-mers. Only the first 100,023 base pairs of the sequence were used for tests. The human genome dataset T2T-CHM13v2.0 can be found and downloaded from the NIH here: [https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_009914755.1/](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_009914755.1/). This assembled genome is 3,117,275,501 base pairs long, but does contain "N" characters, meaning that there are invalid $k$-mers within it that will be skipped by the tool when analyzing the sequence. It contains regions of high repetition and regions of lower repetition.

### Results

All experiments conducted on the _E. coli_ genome were run on an Inspiron 7506 2n1 with 11th Gen Intel(R) Core(TM) i7-1165G7 @ 2.80GHz processor and Windows 11 Pro operating system using Measure-Command. All experiments conducted on the human genome were run on _ and Ubuntu distro 24.04 using the time command. The _E. coli_ experiments can be reproduced using the test.fna file provided in the test folder of the repo (which contains the first 100,023 base pairs of the [ASM30325v2 dataset](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_000303255.2/)), while the human genome experiments can be reproduced using the [T2T-CHM13v2.0 dataset](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_009914755.1/).

#### Runtime

To evaluate the speed of the tool, a variety of runtime measurements were conducted. In all runtime experiments, the seeds used for MurmurHash were held constant at $seed1=42$ and $seed2=24$. Runtime was evaluated under varying input parameters, including two different datasets and different $k$ values, sampling rates, and thread counts.

To compare the runtime effects of varying $k$ values and sampling rates, the first 100,000 base pairs of the _E. coli_ genome were analyzed using 1 thread (_Fig. 1_). Times were collected using Measure-Command. For each setting, the same command was measured 10 times. The average of those 10 runs is reported in figure 1.

| $k$ | sampling rate ($\theta_1$ , $\theta_2$) | Time(s)|
|---|-----------------------------------------|--------|
| 32 | 1.0 , 1.0 | 17.932134 |
| 32 | 0.999 , 0.999 | 29.721933 |
| 32 | 0.5 , 0.5 | 7.782314 |
| 32 | 0.25 , 0.25 | 2.109757 |
| 64 | 1.0 , 1.0 | 29.793514 |
| 64 | 0.999 , 0.999 | 53.727413 |
| 64 | 0.5 , 0.5 | 13.562068 |
| 64 | 0.25 , 0.25 | 3.338586 |
| 96 | 1.0 , 1.0 | 41.829472 |
| 96 | 0.999 , 0.999 | 78.484972 |
| 96 | 0.5 , 0.5 | 20.105112 |
| 96 | 0.25 , 0.25 | 5.191435 |
| 128 | 1.0 , 1.0 | 52.316104 |
| 128 | 0.999 , 0.999 | 100.467052 |
| 128 | 0.5 , 0.5 | 25.367394 |
| 128 | 0.25 , 0.25 | 6.712697 |

**Fig. 1** Runtime when using one thread to analyze the first 100,000 base pairs of the _E. coli_ genome with varying $k$ and sampling rate. Times (seconds) are averaged over 10 runs.

![Graph showing the time to compute the full profile of 100,000 base pairs with varying k-values](https://github.com/kes6384/pairwise-Hamming-distance-profile/blob/6e9f6dcd639313d89a8e7f06ea2f778e1036bc5b/test/resultGraphs/kValues_fullProfile.png)

**Fig. 2** Comparison of runtime when using one thread to compute the full profile of the first 100,000 base pairs of the _E. coli_ genome with varying $k$. Times (seconds) are averaged over 10 runs. Black bars indicate standard deviation.

![Graph showing the time to analyze 32-mers from a 100,000 base pair sequence at different sampling rates](https://github.com/kes6384/pairwise-Hamming-distance-profile/blob/aac3e6575f0949a414fe9e067259d933bc3ab2c1/test/resultGraphs/samplingRate_32.png)

**Fig. 3** Comparison of runtime when using one thread to analyze 32-mers from the first 100,000 base pairs of the _E. coli_ genome at varying sampling rates. Sampling rates are recorded as $\theta_1 * \theta_2$. For all sampling rates, $\theta_1 = \theta_2$. Times (seconds) are averaged over 10 runs. Black bars indicate standard deviation.

![Graph showing the time to analyze the full profile of a 100,000 base pair sequence with different numbers of threads and k of 32](https://github.com/kes6384/pairwise-Hamming-distance-profile/blob/6e9f6dcd639313d89a8e7f06ea2f778e1036bc5b/test/resultGraphs/threadCounts.png)

**Fig. 4** Comparison of runtime to compute the full profile of 32-mers from the first 100,000 base pairs of the _E. coli_ genome with different numbers of threads. Times (seconds) are averaged over 10 runs. Black bars indicate standard deviation.

Based on these experiments, when the full profile is generated ($\theta_1 = \theta_2 = 1.0$), the average runtime increases each time that $k$ increases by 32 (_Fig. 2_). The increase appears to be close to 10 seconds each time. The fastest average runtime of 2.109757 seconds is achieved when $k = 32$, while the slowest average runtime of 100.467052 seconds is observed when $k = 128$ (_Fig. 1_). 

Additionally, increasing the sampling rate results in reduced average runtimes. Specifically, when the sampling rate is $\theta_1 = \theta_2 = 0.5$, the average runtime generally decreases by %50-%60 across all tested $k$ (_Fig. 1_). However, the reduced runtimes do not always reflect the same percentage reduction as the reduction in sampling rate. For example, when $k = 32$, a reduction in sampling rate from $\theta_1 = \theta_2 = 1$ (thus an overall rate of 1.0) to a rate of $\theta_1 = \theta_2 = 0.5$ (an overall rate of 0.25) results in a ~57% reduction in average runtime, despite a 75% reduction in overall sampling rate (_Fig. 3_). However, when sampling rate is reduced from $\theta_1 = \theta_2 = 0.5$ (an overall rate of 0.25) to $\theta_1 = \theta_2 = 0.25$ (an overall rate of 0.0625), the reduction in average runtime is ~73%, which reflects the 75% reduction in overall sampling rate. A discrepancy between the sketch method and the full profile method is especially clear when the rate is changed from $\theta_1 = \theta_2 = 1$ to $\theta_1 = \theta_2 = 0.999$ (a decrease in overall sampling rate of 0.1%). For all $k$, the average runtime was observed to increase by at least 65% in these instances, with the largest increase being ~92%, which occurs when $k = 128$ (_Fig. 1_).

Increasing the number of threads is observed to decrease the average runtime. However, the increase in thread count does not appear to be reflected exactly in the rate at which average runtime decreases. For example, when the thread count is doubled from 1 to 2, the runtime decreases by only ~29%. Further, when the thread count is doubled from 2 to 4, average runtime decreases by ~35% (_Fig 4_).

The tool was also evaluated on the human genome, with different numbers of threads and $k$ values. The entire assembled human genome (3,117,275,501 base pairs) was analyzed with a consistent sampling rate of $\theta_1 = \theta_2 = 0.001$ (_Fig. 5_). Times were collected as the elapsed time reported by /usr/bin/time -v. For each setting, the command was measured 3 times. These average of those 3 runs are reported in figure 5.

| $k$ | Number of Threads | Time (s) |
-----|------------------|---------------
32 | 16 | 1,599.87
32 | 32 | 848.4726667
32 | 64 | 442.9266667
64 | 64 | 520.724
96 | 64 | 616.038
128 | 64 | 713.903
32 | 128 | 301.6463333
64 | 128 | 328.516
96 | 128 | 396.769
128 | 128 | 445.528

**Fig. 5** Runtime when using different thread counts to analyze a sketch of the entire human genome at a sampling rate of 0.001 with varying $k$. Times (seconds) are averaged over 3 runs.

![Graph showing the time to analyze 32-mers from the entire human genome at a sampling rate of 0.001*0.001 with varying thread numbers](https://github.com/kes6384/pairwise-Hamming-distance-profile/blob/8455b6ad67255c1a7333acc83a43b5c014115161/test/resultGraphs/Time%20to%20Analyze%2032-mers%20from%20Human%20Genome%20at%20Sampling%20Rate%20of%200.001_0.001%2C%20with%20Different%20Number%20Threads%20(1).png)

**Fig. 6** Comparison of runtime when using different numbers of threads to analyze 32-mers from the entire human genome at a sampling rate of 0.001*0.001. Times (seconds) are averaged over 3 runs. Black bars indicate standard deviation.

![Graph showing the time to analyze the entire human genome with 64 threads at a sampling rate of 0.001*0.001 and varying k](https://github.com/kes6384/pairwise-Hamming-distance-profile/blob/8455b6ad67255c1a7333acc83a43b5c014115161/test/resultGraphs/Time%20to%20Analyze%20Human%20Genome%20with%2064%20Threads%20at%20a%20Sampling%20Rate%20of%200.001_0.001%2C%20with%20Different%20k%20(1).png)

**Fig. 7** Comparison of runtime when using 64 threads to analyze the entire human genome at a sampling rate of 0.001*0.001 with different $k$. Times (seconds) are averaged over 3 runs. Black bars indicate standard deviation.

For all $k$, increasing the number of threads decreased the average runtime. However, the degree to which increasing the number of threads decreases the runtime varies depending on $k$ (_Fig 5_). Additionally, the average runtime does not always decrease at the same rate at which the number of threads decreases. For example, when $k = 32$, doubling the thread count from 32 to 64 results in a ~48% decrease in average runtime, which _does_ closely reflect the increase in thread count (_Fig. 6_). However, doubling the thread count further from 64 to 128 results in only a ~32% reduction in average runtime.

When the thread count is held constant, the average runtime is observed to increase almost linearly (at a rate of 16-18%) every time that $k$ increases by 32 (_Fig 7_). Each increase in $k$ by 32 results in close to a 100 second increase in average runtime. However, compared to when the sequence length is just 100,000 (_Fig. 2_) as opposed to over 3 billion, the average runtime increases at a lower rate (_Fig 7_). For example, doubling $k$ from 32 to 64 results in only an ~18% increase in runtime compared to ~69% when only 100,000 base pairs of the _E. coli_ genome are analyzed.

#### Memory Usage

Memory efficiency of the tool was evaluated by looking at peak memory usage under different parameters. In all memory experiments, the seeds used for MurmurHash were held constant at $seed1=42$ and $seed2=24$.

To compare the memory usage of the tool under different sampling rates and $k$ values, the first 100,000 base pairs of the _E. coli_ genome were analyzed using 1 thread (_Fig. 8_). Measurements were collected using Windows Task Manager. For each setting, the same command was measured 10 times. The average of those 10 runs is reported in figure 8.

| $k$ | sampling rate ($\theta_1$ , $\theta_2$) | Peak Memory Usage (MB) |
|---|-----------------------------------------|--------|
| 32 | 1.0 , 1.0 | 3.84 |
| 32 | 0.999 , 0.999 | 6.9 |
| 32 | 0.5 , 0.5 | 5.37 |
| 32 | 0.25 , 0.25 | 3.48 |
| 64 | 1.0 , 1.0 | 3.84 |
| 64 | 0.999 , 0.999 | 6.88 |
| 64 | 0.5 , 0.5 | 5.36 |
| 64 | 0.25 , 0.25 | 3.25 |
| 96 | 1.0 , 1.0 | 3.83 |
| 96 | 0.999 , 0.999 | 6.88 |
| 96 | 0.5 , 0.5 | 5.36 |
| 96 | 0.25 , 0.25 | 3.64 |
| 128 | 1.0 , 1.0 | 3.83 |
| 128 | 0.999 , 0.999 | 6.86 |
| 128 | 0.5 , 0.5 | 5.37 |
| 128 | 0.25 , 0.25 | 2.88 |

**Fig. 8** Peak memory usage when using 1 thread to analyze the first 100,000 base pairs of the _E. coli_ genome with varying $k$ and sampling rate. Results (MB) are averaged over 10 runs.

![Graph showing peak memory usage when analyzing 32-mers from a 100,000 base pair sequence with 1 thread and varying sampling rates](https://github.com/kes6384/pairwise-Hamming-distance-profile/blob/ffbd23f8410dcf499605afb519b0cda5b84efa46/test/resultGraphs/Average%20Peak%20Memory%20Usage%20to%20Analyze%2032-mers%20from%20%20100%2C000%20Base%20Pairs%20at%20Different%20Sampling%20Rates.png)

**Fig. 9** Comparison of peak memory usage when using 1 thread to analyze 32-mers from the first 100,000 base pairs of the _E. coli_ genome at different sampling rates. Sampling rates are recorded as $\theta_1 * \theta_2$. For all sampling rates, $\theta_1 = \theta_2$. Memory usage (MB) measurements are averaged over 10 runs. Black bars indicate standard deviation.

$k$ value is observed to have very little effect on the peak memory usage of the tool. For all $k$, when $\theta_1 = \theta_2 = 1.0$, the average peak memory usage is always either 3.84 or 3.83 MB (_Fig. 8_). A similar trend can be observed for $\theta_1 = \theta_2 = 0.5$ and $\theta_1 = \theta_2 = 0.999$. The only sampling rate tested for which this trend does not hold is $\theta_1 = \theta_2 = 0.25$. When $\theta_1 = \theta_2 = 0.25$, the average peak memory usage varies from 2.88 to 3.64 MB, depending on the value of $k$. However, whether the average peak memory usage is larger or smaller does not seem to follow any concrete pattern related to $k$. For example, when $k = 32$ and $\theta_1 = \theta_2 = 0.25$, the average peak memory usage is 3.48 MB. When $k = 64$, it decreases to 3.25 MB. However, when $k = 96$, it again increases to 3.64 MB, and further increasing $k$ to 128 results in the smallest average peak memory usage recorded (2.88 MB).

Changing the sampling rate has an effect on the average peak memory usage. Initially, decreasing the sampling rate from $\theta_1 = \theta_2 = 1.0$ to $\theta_1 = \theta_2 = 0.999$ or $\theta_1 = \theta_2 = 0.5$ results in an increase in average peak memory usage (by ~80% and ~40% respectively when $k = 32$) (_Fig. 9_). However, when sampling rate is further decreased to $\theta_1 = \theta_2 = 0.25$, the averages are reduced by ~9% compared to when $\theta_1 = \theta_2 = 1.0$. Further, once sampling rate is less than $\theta_1 = \theta_2 = 1.0$, decreasing the sampling rate (i.e. from 0.999 to 0.5 and from 0.5 to 0.25) always results in a smaller average peak memory usage. However, this decrease does not perfectly reflect the rate at which the sampling rate is decreased. For example, when $k = 32$, decreasing the sampling rate by %50 from $\theta_1 = \theta_2 = 0.5$ to $\theta_1 = \theta_2 = 0.25$ results in only a 35% reduction in average peak memory usage.

The peak memory usage of the tool was also evaluated using the entire human genome. Varying thread counts and $k$ values were tested with a consistent sampling rate of $\theta_1 = \theta_2 = 0.001$. Measurements were collected as the maximum resident set size reported by /usr/bin/time -v and then converted from kb to MB. Each setting was run 3 times. The averages of the results from these 3 runs are reported in figure 10.

| $k$ | Number of Threads | Peak Memory Usage (MB) |
-----|------------------|---------------
32 | 16 | 760.064
32 | 32 | 760.32
32 | 64 | 760.32
64 | 64 | 760.32
96 | 64 | 760.32
128 | 64 | 760.32
32 | 128 | 760.32
64 | 128 | 760.32
96 | 128 | 759.552
128 | 128 | 760.32

**Fig. 10** Peak memory usage when using a sampling rate of 0.001 to analyze the entire human genome with varying $k$ and thread counts. Results (MB) are averaged over 3 runs.

Both thread count and $k$ appear to have very little effect on memory usage (_Fig 10_). The average peak memory usage is consistently 760.32 MB for almost all combinations of $k$ and thread number evaluated. Small discrepancies are observed when $k = 32$ and thread number is 16 and when $k = 96$ and thread number is 128. The similarity of average peak memory usage between different $k$ matches with what was observed for the first 100,000 base pairs of the _E. coli_ genome (_Fig 8_).

#### Accuracy of Sketch Versions

To evaluate the accuracy of the sketches compared to the full profile, the code was modified to run with randomized seeds for MurmurHash, with two different seeds for the row and column tables. The results of different sampling rates were compared to the ground truth Hamming distance profile of the _E. coli_ dataset. The ground truth was obtained by using the tool to generate the full profile of the _E. coli_ dataset. This ground truth file can be found in the test folder of the repo ([results_fullProfile_10000_32.txt](https://github.com/kes6384/pairwise-Hamming-distance-profile/blob/4e54f659923d2bcd14e9883d7fbed5854451dee9/test/results_fullProfile_10000_32.txt)). For all accuracy experiments, a $k$ of 32 and sequence length of 100,000 were used. The results were replicated 1,000 times for each setting.

Boxplots were generated based on the actual error and relative error for each sampling rate tested. The plots show the error for the counts of Hamming distance 1, 2, ..., 32. The orange lines indicate the mean error for each Hamming distance count. Open circles represent outliers. The dashed blue line on each plot indicates an error of 0. For each sampling rate ($\theta_1 = \theta_2 = 0.999, 0.5, 0.25, 0.1, 0.01$), two plots were generated; one based on actual error (sketch result - ground truth) (_Fig. 12_ and _Fig. 14_) and one based on relative error (actual error / ground truth) (_Fig. 13_ and _Fig. 15_).

Additionally, heatmaps were created based on the average absolute relative error for each sampling rate tested (i.e. $\frac{1}{n} \cdot \sum \frac{|r-r_0|}{r}$) (_Fig. 16_). The heatmaps indicate how different sampling rates affect the accuracy of results at the level of each Hamming distance recorded. These maps were created using a $k$ of 32 and the first 100,000 base pairs of the _E. coli_ dataset. The measurements were replicated 1,000 times for each sampling rate. Each square in the heat maps represents the average absolute relative error for that sampling rate and Hamming distance. Due to a high variability in average absolute relative error across Hamming distances, the heat map was split into two subsections with different ranges (Hamming distance less than 12 and Hamming distance of at least 12). 

For reference, the distribution of true Hamming distances for the dataset was also plotted (_Fig. 11_).

![Distribution of true Hamming distance counts of 32-mers from the first 100,000 base pairs of the E. coli genome.](https://github.com/kes6384/pairwise-Hamming-distance-profile/blob/f4d3c1903fa1830ea78be5146d7d7601f13ab1e8/test/groundTruthPlot.png)

**Fig. 11** Distribution of true Hamming distance counts of 32-mers from the first 100,000 base pairs of the _E. coli_ genome. X-axis is Hamming distance, y-axis is true count of each Hamming distance.

![plot of actual error for sampling rate of 0.5*0.5 with k=32 and sequence length=10,000, across 1,000 replications](https://github.com/kes6384/pairwise-Hamming-distance-profile/blob/f4d3c1903fa1830ea78be5146d7d7601f13ab1e8/test/errorFigures/0.5/error_boxplot.png)

**Fig. 12** Actual error compared to ground truth, across 1,000 replications with a sampling rate of $\theta_1 = \theta_2 = 0.5$, $k=32$, and a sequence length of 100,000 base pairs. Orange lines indicate the mean. Open circles represent outliers.

![plot of relative error for sampling rate of 0.5*0.5 with k=32 and sequence length=100,000, across 1,000 replications, when HD is less than 12](https://github.com/kes6384/pairwise-Hamming-distance-profile/blob/f4d3c1903fa1830ea78be5146d7d7601f13ab1e8/test/errorFigures/0.5/relative_error_boxplot1.png)
![plot of relative error for sampling rate of 0.5*0.5 with k=32 and sequence length=100,000, across 1,000 replications, when HD is at least 12](https://github.com/kes6384/pairwise-Hamming-distance-profile/blob/f4d3c1903fa1830ea78be5146d7d7601f13ab1e8/test/errorFigures/0.5/relative_error_boxplot2.png)

**Fig. 13** Relative error compared to ground truth, across 1,000 replications with a sampling rate of $\theta_1 = \theta_2 = 0.5$, $k=32$, and a sequence length of 100,000 base pairs. Orange lines indicate the mean. Open circles represent outliers.

![plot of actual error for sampling rate of 0.1*0.1 with k=32 and sequence length=100,000, across 1,000 replications](https://github.com/kes6384/pairwise-Hamming-distance-profile/blob/f4d3c1903fa1830ea78be5146d7d7601f13ab1e8/test/errorFigures/0.1/error_boxplot.png)

**Fig. 14** Actual error compared to ground truth, across 1,000 replications with a sampling rate of $\theta_1 = \theta_2 = 0.1$, $k=32$, and a sequence length of 100,000 base pairs. Orange lines indicate the mean. Open circles represent outliers.

![plot of relative error for sampling rate of 0.1*0.1 with k=32 and sequence length=100,000, across 1,000 replications, when HD is less than 12](https://github.com/kes6384/pairwise-Hamming-distance-profile/blob/f4d3c1903fa1830ea78be5146d7d7601f13ab1e8/test/errorFigures/0.1/relative_error_boxplot1.png)
![plot of relative error for sampling rate of 0.1*0.1 with k=32 and sequence length=100,000, across 1,000 replications, when HD is at least 12](https://github.com/kes6384/pairwise-Hamming-distance-profile/blob/f4d3c1903fa1830ea78be5146d7d7601f13ab1e8/test/errorFigures/0.1/relative_error_boxplot2.png)

**Fig. 15** Relative error compared to ground truth, across 1,000 replications with a sampling rate of $\theta_1 = \theta_2 = 0.1$, $k=32$, and a sequence length of 100,000 base pairs. Orange lines indicate the mean. Open circles represent outliers.

The average absolute error was observed to be close to 0 for all Hamming distances (_Fig. 12_ and _Fig. 14_). Additionally, a larger variation in absolute error was seen for Hamming distances with larger true counts (see _Fig. 11_), while the variation in error for Hamming distances with lower true counts is relatively smaller. Further, in comparing across sampling rates, a larger sampling rate appears to result in smaller variance of absolute error. However, the shape of box plots for absolute error remains similar between sampling rates. In contrast to absolute error, larger relative errors were observed for Hamming distances with smaller true counts (_Fig. 13_ and _Fig. 15_). In addition, the average relative error was more consistently and accurately close to 0 for Hamming distances with larger true counts.

![heat map of average absolute relative error for Hamming distances 1-10 and different sampling rates computed over 1,000 replications with k=32 and sequence length=100,000](https://github.com/kes6384/pairwise-Hamming-distance-profile/blob/f4d3c1903fa1830ea78be5146d7d7601f13ab1e8/test/errorFigures/heatmap_1_10.png)
![heat map of average absolute relative error for Hamming distances 10-32 and different sampling rates computed over 1,000 replications with k=32 and sequence length=100,000](https://github.com/kes6384/pairwise-Hamming-distance-profile/blob/f4d3c1903fa1830ea78be5146d7d7601f13ab1e8/test/errorFigures/heatmap_10_32.png)

**Fig. 16** Heat map of average absolute relative error for different Hamming distances (x-axis) and sampling rates (y-axis, $\theta_1=\theta_2$). Averages were calculated based on 1,000 replications with $k=32$ and a sequence length of 100,000 base pairs. Each square represents the average absolute relative error of a Hamming distance and sampling rate pair. Split based on Hamming distance (top=Hamming distance less than 12, bottom=Hamming distance at least 12).

As shown in the heat maps, the average absolute relative error generally decreased as sampling rate increased (_Fig. 16_). However, there were exceptions to this rule when the true Hamming distance counts were smaller. For example, increasing the sampling rate from $\theta_1=\theta_2=0.01$ to $\theta_1=\theta_2=0.1$ resulted in a higher error rate for Hamming distances 1-6. When the sampling rate was $\theta_1=\theta_2=0.999$, the average absolute relative error was consistently the smallest across all Hamming distances. The smallest non-zero error rate (0.00011026237316483948) was observed when $\theta_1=\theta_2=0.999$ and the Hamming distance was 31. However, an error of 0.0 was also observed for Hamming distances 1, 2, 3, 4, 6, and 7 at this same sampling rate. The largest error rate (2.7057142857142855) was observed when $\theta_1=\theta_2=0.01$ and the Hamming distance was 8. Additionally, as reflected in the relative error plots (_Fig. 13_ and _Fig. 15_), the smallest average absolute relative error was also smaller for Hamming distances with larger true counts (see _Fig. 11_).

### Discussion