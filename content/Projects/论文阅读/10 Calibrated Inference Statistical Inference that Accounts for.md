---
title: Calibrated Inference Statistical Inference that Accounts for
date: 2026-12-09
---

[论文地址](https://jmlr.org/papers/v26/23-0714.html)

2022.2.24arxiv; 2025.10 发表在  Journal of Machine Learning Research（JMLR）

Yujin Jeong： 2025 年从斯坦福大学统计系博士毕业

Dominik Rothenhäusler： 目前为斯坦福大学统计系助理教授

----

## 1. Introduction

如何确立科学研究结论的有效性？一个常见的方法是多点重复实验。但是如果每个实验点都有相同的偏差，就会给出错误的结论。

例如研究药物效果的时候一直遗漏一个重要的混杂因素，不同团队使用不同样本分析以这种同样的方式分析，也可能得到相近的有偏差的结果。

于是作者想到可以使用不同的分析方法，看结果是否一致。

研究结果变化的三个来源：

1. 抽样
2. distribution shift：总体的分布变化
3. change in methodology

能否从方法变化带来的偏移中获取distribution shift的变化？

### 1.3 Standard Approach

Consider estimation of $\theta^0=\mathbb{E}[D]$ of $L^2$ r.v. $D\sim \mathbb{P}$. Given data iid $D_1,\cdots,D_n\sim \mathbb{P}$ with $Var(D_i)=\sigma^2\in(0,\infty)$. Estimate $\sigma^2$ via $\hat{\sigma}^2=\frac{1}{n-1}\sum_{i=1}^n (D_i-\bar{D})^2$, then we have asymptotically $(1-\alpha)$-CI
$$
\bar{D}\pm z_{1-\alpha/2} \hat{\sigma}/\sqrt{n}
$$
and CLT
$$
\frac{1}{\sqrt{n}}\sum_{i=1}^n(D_i-\mathbb{E}[D])\overset{d}{\to}N(0,\sigma^2)
$$
More generally for some vector-valued data $D_i\sim \mathbb{P}$, consider a parametrically model $\{p_{\theta}:\theta\in\Omega\}$ of positive probability densities $p_{\theta}$ w.r.t. some $\sigma$-finite measure $\mu$ and $\Omega$ is an open set of $\mathbb{R}^d$.MLE
$$
\hat{\theta}=\arg\max\sum_{i=1}^n \log p_{\theta}(D_i)
$$
for
$$
\theta^0(\mathbb{P})=\arg\max\mathbb{E}[\log p_{\theta}(D)]
$$
Under regularity conditions for $n\to \infty$
$$
\sqrt{n}(\hat\theta-\theta^0)=\frac{1}{\sqrt{n}}\sum_{i=1}^n-\mathbb{E}[\partial_{\theta}^2\log p_{\theta^0}(D)]^{-1}\partial_{\theta}\log p_{\theta^0}(D_i)+o_p(1)\overset{d}{\to} N(0,\Sigma)
$$
where
$$
\Sigma=\mathbb{E}[\partial_{\theta}^2\log p_{\theta^0}(D)]^{-1} Var[\partial_\theta\log p_{\theta^0}(D)]\mathbb{E}[\partial_{\theta}^2\log p_{\theta^0}(D)]^{-1}
$$
Thus based on consistent estimator $\hat\Sigma\to \Sigma$ we can get CI
$$
\hat{\theta_k}\pm z_{1-\alpha/2}\frac{\sqrt{\hat{\Sigma}_{kk}}}{\sqrt{n}}
$$

## 2. Distributional Uncertainty

有一些原因可以导致上面的置信区间不成立。本文主要考虑的是distribution uncertainty s.t. CLT不成立

data scientist draw sample not from target $\mathbb{P}$ but from $\mathbb{P}^{\xi}\not=\mathbb{P}$.

尽管人们可以有一些方法减小偏差，例如re-weighting, regression adjustment, random effect modeling, bias correction, etc.

【分别是什么：

+ re-weighting比较熟悉了，根据covariate shift直接加权
+ regression adjustment：重加权之前，不用直接的mean估计（例如）ATE，而是用回归估计，再加权
+ random effect modeling：例如，$Y_{ij}=\mu+b_j+\epsilon_{ij}$, $b_j$ 是每家医院的治疗水平偏差，$Y_{ij}$ 是每个人的outcome，$\epsilon$ 是个体偏差
+ bias correction：用额外信息/假设估计偏差量，最后修正回来。

】

但是往往还会剩下residual error.

回到mean estimation：误差写成 variation due to sampling + distributional perturbation
$$
\frac{1}{n}\sum_{i=1}^{n} D_i-\mathbb{E}[D]=\frac{1}{n}\sum_{i=1}^n D_i-\mathbb{E}^{\xi}[D] +\mathbb{E}^{\xi}[D]-\mathbb{E}[D]
$$

### 2.1 Empirical examples

Assume we have two replication studies, the first replication study $D_1,D_2,\cdots,D_{n_1}$ drawn iid from $\mathbb{P}$ and the second replication study $D_1',D_2',\cdots,D_{n_2}$ drawn iid from $\mathbb{P}^{\xi}$.

Natural to study the standardized mean difference for some test function $\psi$（均值差/没有distribution shift时的标准差，如果没有distribution shift，差不多是 N(0,1)的分布）
$$
(\frac{1}{n_1}+\frac{1}{n_2})^{-1}\left(\frac{\frac{1}{n_2}\sum_{i=1}^{n_2} \psi(D_i')-\frac{1}{n_1}\sum_{i=1}^{n_1}\psi(D_i)}{\hat{sd}_{\mathbb{P}}(\psi(D))} \right)
$$

左下图：GTEx（ 基因型—组织表达）导出的结果。

拿到目标生物组织的数据和肝脏的数据，分别有 $n_1,n_2$ 个样本，每个样本统计了各个基因的表达量（基因表达了多少）。目标组织是target $\mathbb{P}$，肝脏是认为实际统计的 $\mathbb{P}^{\xi}$. 用 $D_{ij},D_{ij}'$ 表示第 $i$ 个样本第 $j$ 个基因的表达量。

抽了 $1000$ 对基因，计算 $\psi_l(D_i)=D_{i,j_l}D_{i,k_l}$ ($1\le l\le 1000, (j_l,k_l)$ 为第 $l$ 对基因)

计算标准化后的偏差
$$
Z_l=\frac{\bar{\psi}_{l,2}-\bar{\psi}_{l,1}}{\hat{sd}_P(\psi_l(D))\sqrt{1/n_1+1/n_2}}
$$
左上图：两项重复研究导出的结果。

作者自己造了 $180$ 个 $\psi_l$ 计算了上面同样的内容。

现在有了 $L$ 个数据（左上 $L=180$, 左下 $L=1000$），去画QQ plot（quantile-quantile）用的是正态分位数-$Z_l$。红色参考线是 $y=x$.

结论是，QQ plot中真实数据比普通抽样方差更大（斜率更陡），而且真实数据也几乎是直线，意味着这是放缩了方差的正态。（左边两张图）。右边两张是作者自己建模（后文方法）模拟出来，符合这些特点，所以作者觉得他的建模是有点道理的。

### 2.2 The Isotropic Perturbation Model

Recall probability theory, any random variable $D$ on a finite or countably infinite dimensional probability space can be written as a  measurable function $D\overset{d}{=}h(U)$ ($h$ may not be unique but our result will be independent from the choice of $h$) where $U$ is a uniform r.v. on $[0,1]$.(actually real analysis: any Borel measurable function on Polish(completly metrizable+separable) space can be write in this form). Thus w.l.o.g. only consider pertuabation on $[0,1]$.

Take $m$ bins $I_k=[(k-1)/m,k/m]$ and $W_k$ be iid positive r.v. with finite variance, $1\le k\le m$. Set $\xi=(W_1,\cdots,W_m)$.

Define 
$$
\mathbb{P}^{\xi}(U\in \bullet)=\sum_{k}\mathbb{P}(I_k\cap \bullet) \frac{W_k}{\sum_{k}W_k/m}
$$
Let $m=m(n)$ s.t. $n/m(n)$ converges to some limit $r\in (0,\infty)$.

Conditionally on $\xi$, set $(D_1^n,\cdots,D_n^n)$ be iid draws from $\mathbb{P}^\xi$ and $D_i^n$ take value in $\mathcal{D}$.

**Lemma1** For any Borel-measurable $L^2$ function $\psi:\mathcal{D}\mapsto \mathbb{R}^l$ we have
$$
\frac{1}{\sqrt{n}} \sum_{i=1}^n (\psi(D_i^n)-\mathbb{E}[\psi(D)])\overset{d}{\to} N(0,\delta^2Var_\mathbb{P}(\psi(D)))
$$
with
$$
\delta^2=1+\frac{rVar(W_1)}{\mathbb{E}[W_1^2]}
$$

### 2.3 Asymptotic Behaviour of M-estimators

Will consider the asymptotic behavior of this “M-estimator”
$$
\hat{\theta}=\arg\min_{\theta\in\Omega}\frac{1}{n}\sum_{i=1}^n L(\theta,D_i^n)
$$
for a target defined by
$$
\theta^0=\arg\min_{\theta\in\Omega}\mathbb{E}[L(\theta,D)]
$$
where $L$ is a Borel-measurable loss function and $\Omega$ is an open subset in $\mathbb{R}^d$. This includes the case of MLE by $L(\theta,D)=-\log p_\theta(D)$.

**Lemma 2 (Consistency of M-estimators)** Assume $\theta\mapsto L(\theta,D)$ is continuous and $\inf_{|\theta-\theta'|\le \delta} L(\theta,D)$ is $L^2(\mathbb{P})$ for every $\theta',\delta$. We assume $\mathbb{E}[L(\theta,D)]$ has unique minimum. Then $\hat{\theta}-\theta^0=o_p(1)$.

**Lemma 3 (Asymptotic normality of M-estimators)** For each $\theta\in\Omega$ assume $\theta\mapsto L(\theta,D)$ is $C^2$ for every $D$.Assume the matrix $\mathbb{E}[\partial_{\theta}^2 L(\theta^0,D)]$ exists and non-singular. Assume $\theta\mapsto L(\theta,D)$ 's third order derivatives are bounded by a fixed function $h(D)$ for every $\theta$ in a neighborhood of $\theta^0$. Assume $\partial_\theta L(\theta^0,D),\partial_{\theta}^2 L(\theta^0,D),h(D)$ are $L^2(\mathbb{P})$. Assume $\hat\theta-\theta^0=o_p(1)$ where $\theta^0$ satisfies $\mathbb{E}[L(\theta^0,D)]=0$. Then
$$
\sqrt{n}(\hat{\theta}-\theta^0)=-\frac{1}{\sqrt{n}}\sum_{i=1}^n \mathbb{E}[\partial_\theta^2 L^2(\theta^0,D)]^{-1} \partial_{\theta} L(\theta^0,D_i^n)+o_p(1)
$$

### 2.4 The Standard Mode of Inference Fails

consider the case estimating $\theta^0$ via $\hat{\theta}=\frac{1}{n}\sum_{i=1}^n D_i^n$.
$$
\sigma_{naive}^2=\frac{1}{n}\sum_{i=1}^n(D_i^n-\frac{1}{n} \sum_{j=1}^n D_j^n)^2=Var_{\mathbb{P}}(D)+o_p(1)
$$
However the asymptotic variance of $\hat{\theta}$ is $\frac{\delta^2}{n}Var_{\mathbb{P}}(D)$

Will discuss how to estimate $\delta$ from data in section3.

## 3. Calibrated Inference

**Example1(OLS with several specifications)** Want to estimate the causual effect of some variable $X_1$ on the target $Y$. On observational data, this usually done by regress $Y$ on $X_1$ and suitable covariates under suitable assumptions. Suppose the researcher performed $K$ times OLS on different sets of covariates including $X_1$, denoted by $X^{S_1}, \cdots,X^{S_K}$. Then the researcher has $K$ estimators for regression coefficienct for $X_1$ $\hat\theta^1,\cdots,\hat\theta^K$ where
$$
\hat\theta^k=\left(\sum_{i=1}^n X_i^{S_k} (X_i^{S_k})^T \right)^{-1}_{1,\bullet} \sum_{i=1}^n X_i^{S_k} Y_i
$$
this example illustrates we can have many estimates for an estimator.

If these $\hat\theta^k$ are M-estimators, then by lemma2,3 we have
$$
\hat\theta^k-\theta^k=\frac{1}{n}\sum_{i=1}^n \phi^k(D_i)+o_p(\frac{1}{\sqrt{n}})
$$
for some $\theta^k=\arg\min\mathbb{E}[L^k(\theta,D)]$ where $L^k$ is the k-th loss function.

We propose an assumption from this:

**Assumption 1** The estimators $\hat{\theta}^k,1\le k\le K$ are asymptotically linear. That is, 
$$
\hat\theta^k-\theta^k=\frac{1}{n}\sum_{i=1}^n \phi^k(D_i)+o_p(\frac{1}{\sqrt{n}})
$$
and the influence functions $\phi^k$ satisfies $\mathbb{E}[\phi^k(D)]=0$ and $0<Var_\mathbb{P}[\phi^k(D)]<\infty$.

**Assumption 2** $\theta^k=\theta^0, \forall 1\le k\le K$.

### 3.1 Confidence Intervals

Try to construct CI for $\theta^0$.

Assume now we have $\hat \theta^1,\cdots,\hat\theta^K$ estimators for $\theta^0$ with influence functions $\phi^k(D)$ defined in assumption1. Assume for simplicity: the influence functions are uncorrelated and have the same variance $\sigma^2>0$ under $\mathbb{P}$. Will discuss how to construct CI for different variance later.

Define
$$
\hat\theta^{pooled}=\frac{1}{K}\sum_k \hat\theta^k
$$
Recall (联合分布，两边都是向量)
$$
\sqrt{n}(\hat\theta^k-\theta^0)_{k=1,\cdots,K}\overset{d}{=}\delta\sigma(Z_k)_{k=1,\cdots,K}+o_P(1)
$$
Thus
$$
\sqrt{n}(\hat\theta^{pooled}-\theta^0)\overset{d}{=}\delta\sigma\bar{Z}+o_P(1)
$$
Define between-estimator variance
$$
\hat\sigma^2_{bet}=\frac{1}{K-1}\sum_{k=1}^K (\hat \theta^k-\hat\theta^{pooled})^2
$$
Thus
$$
\hat\sigma^2_{bet}\overset{d}{=}\frac{\delta^2\sigma^2}{n}\frac{1}{K-1}\sum(Z_k-\bar{Z})^2+o_P(1/n)\overset{d}{=}\frac{\delta^2\sigma^2}{n}\frac{\chi_{K-1}^2}{K-1}+o_P(1/n)
$$
**Assume** we know $\sigma^2$, then we can estimate
$$
\hat{\delta^2}:=\frac{n\hat\sigma^2_{bet}}{\sigma^2}\overset{d}{\to}\delta^2\frac{\chi_{K-1}^2}{K-1}
$$
Combing results above
$$
\frac{\hat\theta^{pooled}-\theta^0}{\hat{\sigma}_{bet}/\sqrt{K-1}}\overset{d}{\to}t_{K-1}
$$
which gives an $1-\alpha$ CI for $\theta^0$:
$$
\hat{\theta}^{pooled}\pm t_{K-1,1-\alpha/2}\frac{\hat\sigma_{bet}^2}{\sqrt{K-1}}
$$
When the influence functions have different variances, the author recommends "inverted variance weighting". Thus we need to estimate $Var_{\mathbb{P}}(\phi^k(D))$ first. Use a direct method:
$$
\widehat{Var_{\mathbb{P}}(\phi^k(D))}=\frac{1}{n}\sum_{i=1}^n(\hat{\phi}^k(D_i)-\frac{1}{n}\sum_{i=1}^n\hat\phi^k(D_i))^2
$$
**Proposition 4** Suppose $\phi^k(D)$ has finite 4-th moments. Furthermore suppose the estimation of influence function is consistent:
$$
\frac{1}{n}\sum_{i=1}^n(\hat\phi^k(D_i)-\phi^k(D_i))^2=o_P(1)
$$
Then
$$
\widehat{Var_{\mathbb{P}}(\phi^k(D))}=Var_{\mathbb{P}}(\phi^k(D))+o_P(1)
$$
**Theorem 6** Suppose assumptions 1,2 and influence functions $\phi_1(D),\cdots,\phi_k(D)$ are uncorrelated. Let $\hat{\theta}^W=\sum_{k=1}^K \alpha_k \hat\theta_k$ be the inverse weight estimator with weight
$$
\hat{\alpha}_k=\frac{1/\widehat{Var_{\mathbb{P}}(\phi^k(D))}}{\sum_{j=1}^K 1/\widehat{Var_{\mathbb{P}}(\phi^j(D))}}
$$
Let
$$
\hat\sigma^2_{bet}=\frac{1}{K-1}\sum_{k=1}^K (\hat \theta^k-\hat\theta^{W})^2
$$
Then for any $\alpha\in(0,1)$, fixed $K$ and $n\to \infty$ we have
$$
\mathbb{P}(\theta^0\in[\hat{\theta}^W\pm t_{K-1,1-\alpha/2}\frac{\hat\sigma_{bet}}{\sqrt{K-1}}])\to 1-\alpha
$$

### 3.2 Practical Implications for Stability Analyses

要求影响函数不类似，否则大家一起往同一个方向偏移，修正就没用了。

但都是定性分析了。

## 4. Simulation Study











