# Separation certificates and score

The claim is a lower bound on the separation of each supplied packing for the spherical-cap packing problem posed by P. M. L. Tammes (1930). The comparisons use the frozen records embedded in the task checker, version `a9458f93be3a` (full source attributions as of 2026-11-03 are listed in `README.md`).

## Exact comparison

Every coordinate is a decimal string with 25 fractional digits. Multiply each row by $10^{25}$ to obtain a nonzero integer vector $v_i$. Put $q_i=v_i\cdot v_i$, $p_{ij}=v_i\cdot v_j$ and $Q_{ij}=q_iq_j$. The common scale cancels, so the cosine is $p_{ij}/\sqrt{Q_{ij}}$. The cosine maximum determines the minimum angle because cosine decreases on $[0,\pi]$.

For each instance there are positive products. Nonpositive products therefore cannot maximize the cosine. On positive products the comparison of two cosines reduces to the integer comparison

$$
p_{ij}^2 Q_{kl} \mathrel{\gtrless} p_{kl}^2 Q_{ij}.
$$

For the maximizing pair (found after floating-point candidate prefiltering and exact integer verification of all candidate pairs), the checker uses $s=\lfloor 2^{256}\sqrt{Q}\rfloor$, computed by taking an integer square root after shifting $Q$ left by 512 bits. Consequently

$$
\frac{2^{256}p}{s+1} < \frac{p}{\sqrt Q} \le \frac{2^{256}p}{s} = c_{\mathrm{hi}}.
$$

The checker divides each row by its integer content first. This preserves every cosine. The upper endpoint exceeds the true maximum by at most $2^{-256}$, since $s\ge 2^{256}$ and the maximum is at most one.

## Independent contact graph

`certify.py` uses the integer vectors directly, without floating-point screening. For $D=10^{32}$ and positive product it evaluates

$$
b_{ij}=\operatorname{isqrt}\left(\left\lfloor D^2p_{ij}^2/Q_{ij}\right\rfloor\right),\qquad B=\max_{i<j} b_{ij}.
$$

Thus $B/D\le c_{\max}<(B+1)/D$. Pairs provably below the running maximum by more than the contact window are discarded by squared integer comparison. The running maximum only increases. Inside the top bin the exact comparison above identifies a unique maximizing pair in each instance.

Define an edge when the pair cosine is within $10^{-22}$ of the maximum. The integer window is $W=10^{10}$. If $B-b_{ij}<W$ the edge is present; if $B-b_{ij}>W$ it is absent. The program checks that no pair falls in the ambiguous equality bin. This gives an exact threshold graph for the rounded submission, distinct from the single edge attaining the exact maximum. An isolated vertex has no contact at this threshold.

The bounds below are rounded **up** to 18 places from the independent intervals. Pair indices start at zero. Degree counts are ordered as $(n_0,n_3,n_4,n_5)$; all other counts vanish.

| Size | Cosine upper bound | Maximizer | Edges | Degree counts | Value |
|---:|---:|:---|---:|:---|---:|
| 72 | 0.906849285444439901 | 3, 4 | 147 | 0, 12, 42, 18 | 30 |
| 85 | 0.922004026341770239 | 1, 62 | 162 | 3, 24, 38, 20 | 30 |
| 100 | 0.933385128902568905 | 20, 47 | 192 | 3, 28, 45, 24 | 30 |
| 110 | 0.939026290862824664 | 39, 68 | 208 | 5, 31, 47, 27 | 30 |
| 130 | 0.948266309314090967 | 63, 71 | 270 | 0, 30, 50, 50 | 30 |
| 150 | 0.955020893899510089 | 53, 122 | 300 | 0, 48, 54, 48 | 30 |
| 161 | 0.958127159881111364 | 15, 154 | 311 | 5, 40, 78, 38 | 76.5394 |
| 218 | 0.968881995144702514 | 66, 204 | 428 | 3, 54, 111, 50 | 30 |
| 250 | 0.972800885003417549 | 183, 208 | 474 | 14, 56, 120, 60 | 100 |
| 400 | 0.982883515701321158 | 52, 90 | 790 | 5, 80, 235, 80 | 100 |

## Gains and points

At 250 the certified gain exceeds $1.78275758\times10^{-6}$, against a target of $5.41\times10^{-7}$. At 400 it exceeds $2.20110566\times10^{-5}$, against $3.41\times10^{-7}$. At 161 the gain is between $1.47348886\times10^{-8}$ and $1.47348887\times10^{-8}$, above the beat tolerance of $10^{-10}$ but below the target of $8.32\times10^{-7}$. For the remaining seven sizes both endpoints of the independent interval, even after adding $2^{-256}$ to its upper end, lie within the match tolerance.

The standalone checker reports **L3**. Two gains meet their targets; L4 requires three. Let $v_{161}$ be the unrounded instance score, displayed as 76.5394. Applying the checker's downward rounding to the mean and then the Judge conversion gives

$$
T=\frac{\lfloor 1000(7\cdot30+2\cdot100+v_{161})\rfloor}{10000}=48.6539,\qquad
P=\min\left(50,20+\frac{8(48.6539-30)}7\right)=41.318742857\ldots.
$$

The L3 cap does not reduce this score.
