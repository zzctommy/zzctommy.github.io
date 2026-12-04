---
title: 7 Generalizing causal inferences from individuals in
date: 2026-12-04
---

[文章地址](https://doi.org/10.1111/biom.13009) 

2019.6发表于 Biometrics

作者都是学界的，健康证据综合中心/统计系/流行病学系

---

## 1 INTRODUCTION

文章研究如何把RCT的实验结果推广到target population.

## 2 TARGETS OF INFERENCE

$\mathcal{A}$ 所有治疗方案。

For $\forall a\in \mathcal{A}$, $Y^a$ potential outcome.

data: iid $(X_i,S_i,S_i\times A_i,S_i\times Y_i)$, $n=n_1+n_0$, $n_1=n_{S=1},n_0=n_{S=0}$ where $S=1$ means randomized individual, $S=0$ means nonrandomized trial-eligible individual. $X_i$ are covariates. 

目标是 $\mathbb{E}[Y^a]$ 和 ATE $\mathbb{E}[Y^a-Y^{a'}]$ where $a,a'\in \mathcal{A}$.

In general $\mathbb{E}[Y^a-Y^{a'}]\not=\mathbb{E}[Y^a-Y^{a'}|S=1]$，因为covariates在 $S=1$ 和 $S=0$ 未必有相同的分布，加上治疗异质性（对不同的 $X$ ATE 不同）。

## 3 IDENTIFIABILITY CONDITIONS FOR POTENTIAL OUTCOME MEANS

Assumptions:

(a) $A_i=a$ then $Y_i=Y_i^a$ for every $a\in \mathcal{A}$.

(b) mean exchangeability in the trial: $\mathbb{E}[Y^a|X,S=1,A=a]=\mathbb{E}[Y^a|X,S=1]$ for every $a\in \mathcal{A}$.

(c) $\mathbb{P}[A=a|X=x,S=1]>0$ for every $a\in \mathcal{A}$ (连续协变量理解成density几乎处处大于 $0$)

**(d) Mean generalizability** : $\mathbb{E}[Y^a|X,S=1]=\mathbb{E}[Y^a|X]$.（比经常假设的  $Y^a\perp S|X$ 弱）

(e) $\mathbb{P}[S=1|X=x]>0$ for every $x$ has positive density in target population.

前三个条件是一个好的实验下应当假设满足的，后两个条件可以把RCT的结果推广到target population。

## 4 IDENTIFICATION

$$
\mathbb{E}[Y^a|X]=\mathbb{E}[Y^a|X,S=1]=\mathbb{E}[Y^a|X,S=1,A=a]=\mathbb{E}[Y|X,S=1,A=a]
$$

$$
\mathbb{E}[Y^a]=\mathbb{E}_X[\mathbb{E}[Y|X,S=1,A=a]]\quad \forall a\in \mathcal{A}
$$

$$
\mathbb{E}[Y^a-Y^{a'}]=\mathbb{E}_X[\mathbb{E}[Y|X,S=1,A=a]]-\mathbb{E}_X[\mathbb{E}[Y|X,S=1,A=a']]
$$

## 5 ESTIMATION

want to estimate $\mu(a)=\mathbb{E}_X[\mathbb{E}[Y|X,S=1,A=a]]$.

### 5.1 Outcome model–based estimator

$$
\hat{\mu}_{OM}(a)=\frac{1}{n}\sum_{i=1}^n \hat{g}_a(X_i)
$$

where $\hat{g}_a(X)$ is the estimator for $\mathbb{E}[Y|X,S=1,A=a]$  for $a\in \mathcal{A}$.

Typically we posit a finite-dim parametric model $g_a(X|\theta)$ and estimate $\theta$.

### 5.2 IP weighting estimators

$$
\hat{\mu}_{IPW1}(a)=\frac{1}{n}\sum_{i=1}^n\frac{S_iI(A_i=a)Y_i}{\hat{p}(X_i)\hat{e}_a(X_i)}
$$

where $\hat{P}(X)$ is an estimator for $\mathbb{P}[S=1|X]$ and $\hat{e}_a(X)$ is an estimator for $\mathbb{P}[A=a|X,S=1]$ for $a\in \mathcal{A}$.
$$
\hat{\mu}_{IPW2}(a)=\left(\sum_{i=1}^n\frac{S_iI(A_i=a)}{\hat{p}(X_i)\hat{e}_a(X_i)}\right)^{-1}\sum_{i=1}^n\frac{S_iI(A_i=a)Y_i}{\hat{p}(X_i)\hat{e}_a(X_i)}
$$
两个estimator的方差没有明确的优劣，第二个estimator给出参加测试的人min和max之间的估计值，很多时候更合理（例如二元potential outcome）。

### 5.3 Augmented IP weighting estimators

$$
\hat{\mu}_{AIPW1}(a)=\frac{1}{n}\sum_{i=1}^n\left(\frac{S_i I(A_i=a)}{\hat{p}(X_i)\hat{e}_a(X_i)}(Y_i-\hat{g}_a(X_i))+\hat{g}_a(X_i)\right)
$$

我不想看了，nothing new。

AI： 所以，**如果以“新的识别思想或全新的估计原理”衡量，这篇文章的新意有限；如果以“针对重要研究设计建立清楚、完整、可操作的方法”衡量，它的贡献比较明确。** 这也符合其 *Biometric Practice* 栏目的定位。 













