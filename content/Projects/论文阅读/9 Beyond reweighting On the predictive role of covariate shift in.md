---
title: 9 Beyond reweighting On the predictive role of covariate shift in effect generalization
date: 2026-12-06
---

[论文地址](https://doi.org/10.1073/pnas.2427181122)

2025.11.3发表在PNAS（ 《美国国家科学院院刊》 ）

作者：

Ying Jin： 哈佛大学，数据科学计划与医疗政策系 

Naoki Egami： 哥伦比亚大学，政治学系

 Dominik Rothenhäusler： 斯坦福大学，统计系 

---

## 1 Introduction

目前关于如何把实验人群的数据推广到目标人群中去主要的方法是covariate shift，也就是统计一些协变量然后假设实验人群和目标人群在相同协变量下的ATE是相同，但是实际上这只能解释很少一部分实际分布的偏移，也就是经常假设的 $P(Y|X)=Q(Y|X)$ （P：experimental population；Q：target population）并不总是合理。

明确地：

covariate shift：实验人群与目标人群的协变量分布不同

conditional shift：$P(Y|X)\not= Q(Y|X)$

distributional shift：二者共同引起的 $P_{X,Y}\not=Q_{X,Y}$

### 1.1. This Work: The Predictive Role of Covariate Shift.

两种已有思路：

+ 假设没有conditional shift。并不合理的假设
+ 考虑最坏的conditional shift。给出的限制范围太宽，实际用处有限。

> Instead, we offer a data-adaptive middle ground-shift in the unobserved conditional shift is nonnegligible but is predictable from the observed covariate shift. Our results shall serve as the empirical and conceptual basis for developing new methods and models beyond the covariate shift assumption.

### 1.2 Scope of the Paper.

本文主要针对这样的研究环境：不同地点的研究者尽量保持实验和人群一致，但由于现实限制，仍产生了一些非刻意的差异。多地点重复研究就是典型例子。

如果差异是研究者刻意制造的，例如一个地点只招大学生，另一个只招中年人，或者主动改变实验材料，就不属于本文主要解释的情境。

另外，他们关心：利用source population的数据给target population一个预测区间后，这个区间能否可靠地覆盖target 的ATE的**估计值**。这里预测的是**目标地点的估计值，而不是真实效应本身**，因为真实效应未知，无法直接用来检验方法。

### 1.3. Related Work.

有不少文献，看起来整理的不错。

## 2. Motivating Applications and Methodological Problem

### 2.1. Motivating Applications: Multisite Replication Projects.

两个大规模multisite社会学实验。multisite使得数据可以有效模拟从某个实验人群推广到目标人群。

### 2.2. Notation and Setup.

index hypothesis by  $k\in\{1,2,\cdots,K\}$, index sites by $j\in\{1,2,\cdots,N\}$.

Each hypothesis $k$ is tested by a randomized experiment $\mathcal{J}_k\subseteq\{1,2,\cdots,N\}$.

Each $j\in \mathcal{J}_k$, independently collects $n_j^{(k)}$ participants and data $D_j^{(k)}=\{X_i^{(j,k)},Y_i^{(j,k)},T_i^{(j,k)} \}_{i=1}^{n_j^{(k)}}$, where $X_i$ are covariates, $T_i\in\{0,1\}$ binary treatment, $Y_i$ is the outcome.  

Within each site, define the parameter of our interest $\theta_j^{(k)}$, e.g. ATE. 假设存在渐进正态&consistent  的 estimator $\hat{\theta}_j^{(k)}$.

Assume $D_j^{(k)}$ are drawn iid from $S_j^{(k)}$(第j个地点，第k个问题 $(X,T,Y)$ 的联合分布)

将会考虑（对某个固定研究问题 $k$）从 $j_1\to j_2(j_1\not= j_2)$  的推广，population in site $j_1$: source population $P$;population in site $j_2$: target population $Q$.

假设观察到 $P$ 的所有数据，但 $Q$ 只观察到协变量。

### 2.3. Challenge: Covariate Shift Cannot Explain Away Distributional Shift.

introduction内容的重复强调。还有一些数据。

## 3. The Predictive Role of Covariate Shift

### 3.1. Comparing the Strength of Covariate Shift and Conditional Shift.

Throughout the paper, we suppose the goal is to understand how causal effects change across sites.

Write the difference of causal effect as（$\pi$: treatment assignment probability）
$$
\theta_Q-\theta_P=\mathbb{E}_Q[\phi(T,Y)]-\mathbb{E}_P[\phi(T,Y)]\quad where\quad \phi(T,Y)=\frac{T}{\pi}Y-\frac{1-T}{1-\pi}Y
$$
Write the difference as "covariate shift + conditional shift"
$$
\mathbb{E}_Q[\phi]-\mathbb{E}_P[\phi]=(\mathbb{E}_Q[\phi_P(X)]-\mathbb{E}_P[\phi_P(X)])+\mathbb{E}_Q[\phi_Q(X)-\phi_P(X)]
$$
where $\phi_P(X):=\mathbb{E}_P[X]$.

常见文献的covariate shift 假设（常常被违反）

**Assumption1** $P(\phi|X)=Q(\phi|X)$ holds $P_X$-a.s.

set $sd_P(Z):=\sqrt{Var_P(Z)}$ standard deviation.

Relative conditional shift, relative covariate shift are defined as
$$
\frac{\mathbb{E}_Q[\phi-\phi_P(X)]}{sd_P(\phi-\phi_P(X))}\quad and \quad\frac{|\mathbb{E}_Q[\phi_P(X)]-\mathbb{E}_Q[\phi_Q(X)]|}{sd_P(\phi_P(X))}
$$
将用上式左边的方式衡量条件偏移的大小，但是右边在分母 $sd_P(\phi_P(X))$ 离 $0$ 很近的时候数值不稳定（如果 $X$ 几乎解释不了 $\phi$  的变化，那么 $\phi_P$ 几乎是一个常数，分母就会很小）。解决办法是引入Mahalanobis-type stabilized measure
$$
\sqrt{\frac{1}{L}\sum_{l=1}^L\frac{(\mathbb{E}_Q[X_l]-\mathbb{E}_P[X_l])^2}{Var_P(X_l)}}
$$
这里假设 $X_l$ uncorrelated（通过一些线性变换）

### 3.2. Empirical Evidence: Covariate Shift Can Bound Conditional Shift.

For site pair $(j_1,j_2)$ and hypothesis index $k$, $P=S_{j_1}^{(k)},Q=S_{j_2}^{(k)}$.

appendix developed estimator of relative conditional shift $\hat{t}_{Y|X}^{j_1\to j_2,(k)}$, estimator of stabilized relative covariate shift $\hat{t}_{X}^{j_1\to j_2,(k)}$, double robust estimators for $sd_P(\phi-\phi_P(X)),sd_P(\phi_P(X))$.

数值实验结论：

+ 两种 shift 的大小会随研究背景变化，例如跨国家的 shift 往往更大。
+ 尽管绝对大小在变，conditional shift 的绝对值大多数时候不超过 covariate shift：$|\widehat t_{Y\mid X}|\leq \widehat t_X$.
+ conditional shift 较大的情形，往往也伴随着较大的 covariate shift。

### 3.3. Theoretical Analysis: Random Distribution Shift Model.

$$
\hat{\theta}_Q-\hat{\theta}_P=(\hat\theta_Q-\theta(Q))+(\theta(Q)-\theta(P))+(\theta(P)-\hat{\theta}_P)
$$

分解成sampling uncertainty+random shift+sampling uncertainty

Assume exists unmeasured covariate $U$ s.t. $Y=g(T,X,U)$.(作者这里的定义有问题啊，都没说 $U$ 是什么)

#### 3.3.1. Random distribution shift.

Let events $\{C_m^{(M)}\}_{m=1}^{M}$ be a disjoint covering of sample space of $(X,U)$, with $\mathbb{P}[C_m^{(M)}=1]=1/M$. For any event $E$ define
$$
Q(E)=\sum_{m=1}^M P(E|C_m^{(M)})\cdot \frac{W_m}{\sum_{m'=1}^M W_{m'}}
$$
Where $W_m$ are iid positive r.v. that are bounded away from $0$ with finite variance.（文章 $Q$ 的定义疑似多除了一个 $M$）

treatment indicator $T$ is assumed to be independent of $(X,U)$ and its distribution is invariant across sites.

每个小块内的条件分布保持，但是随机微扰每个小块出现的概率。

**Assumption2** The outcome is an known function $Y=g(T,X,U)$ for the treatment $T$ observed covariates $X$ and unobserved modifiers $U$.

**Assumption3** 沿用上面的划分 $C_m$. Any function in $L^2(P)$ can be approximated by step functions w.r.t. $C_m$. The target distribution is obtained as above randomly. In addition, $T\perp (X,U)$ under $P,Q$ and $P(T=1)=Q(T=1)$.

记 $n_P,n_Q$ 为样本量。

**Assumption4** The sample size obey $n_Q/M\to r_Q$ and $n_P/M\to r_P$ for some constants $r_Q,r_P>0$ as $M\to \infty$.

**Theorem1** Set $\hat{\mathbb{E}}$ be sample mean. Under assumptions 2,3,4 and function $\Psi(T,X,U)\in L^2(P)$ we have
$$
s_n^{-1}(\hat{\mathbb{E}}_Q[\Psi]-\hat{\mathbb{E}}_P[\Psi])\overset{d}{\to} N(0,1) 
$$
where
$$
s_n^2=(\frac{1}{n_P}+\frac{1}{n_Q})Var_P(\Psi)+\delta^2_M Var_P(\mathbb{E}_P[\Psi|X,U])
$$
and（strength of perturbation）
$$
\delta_M^2=\frac{1}{M}\frac{\mathbb{E}[W^2]}{\mathbb{E}[W]^2}
$$

#### 3.3.2. Why covariate shift often upper bounds conditional shift.

Set $\hat{\theta}_P=\hat{\mathbb{E}}_P[\phi], \hat{\theta}_Q=\hat{\mathbb{E}}_Q[\phi]$ and $\Psi=\phi-\phi_P(X)$

Using CLT  we can calculate
$$
\text{relative conditional shift}^2\overset{d}{=}(\frac{1}{n_P}+\frac{1}{n_Q}+\delta_M^2\frac{Var_P[\mathbb{E}_P[\Psi|X,U]]}{Var_P[\Psi]})Z_1+o_P(\delta_M)
$$
where $Z_1\sim \chi_1^2$
$$
\text{stabilized covariate shift}^2\overset{d}{=}(\frac{1}{n_P}+\frac{1}{n_Q}+\delta_M^2)\frac{Z_L}{L}+o_P(\delta_M)
$$
where $Z_L\sim \chi_L^2$. Note $Z_L/L\to 1(L\to \infty)$.

所以乘以分布的分位数可以给出以某个概率二者互相bound。

## 4. Effect Generalization Exploiting the Predictive Role

### 4.1. Constructing Prediction Intervals.

define $\hat{r}=\hat{t}_{Y|X}/\hat{t}_{X}$：estimated conditional shift/estimated stabilized covariate shift.分母往往可以知道，但是分子没法从数据中来。

If we can know the distribution of $\hat{r}$, then we can get CI: $\mathbb{P}[r_L\le r\le r_U]\ge 1-\alpha$.

use $\hat{t}_{Y|X}=\frac{\hat{\theta}_Q-\hat{\theta}_w}{\hat{s}_{Y|X}}$ : (target estimation - source estimation) / sd estimation, we can get CI the $\hat{\theta}_Q$:
$$
\hat{C}=[\hat{\theta}_w+r_L \hat{t}_X \hat s_{Y|X},\hat{\theta}_w+r_U \hat{t}_X \hat s_{Y|X}]
$$
接下来就是如何构造合理的 $r_L,r_U$.

+ constant calibration：例如直接令 $r_L=-1,r_U=1$（或者别的常数），理论依据在3.3节。如果你除了target population 的covariate的分布以外没有信息，那么这么做是合理的。
+ Data-adaptive calibration.方法之后写。

### 4.2. Empirical Evaluation.

#### 4.2.1. Without any auxiliary data.

用constant calibration，与几类方法比较：iid（assume $P=Q$）；WorstCase：考虑KL distance $\le \rho$ 里最差的情况($\rho$ 从数据里估，作者把方法放附录了，我没看)；3. oracle（prediction interval from true data，unrealistic）

### 4.2.2. With auxiliary data.

我们对很多假设已经有了跨站点的数据，现在要检验一个新的假设。

Set $\mathcal{K}_{exist}\subseteq \{1,2,\cdots,K\}$ and $\mathcal{K}_{eval}=\{1,2,\cdots,K\}\setminus \mathcal{K}_{exist}$.

直接算 $\mathcal{K}_{exist}$ 给出的 $r$ 的经验分位数（总共 $|\mathcal{K}_{exist}|$ 个数据），就可以用 $\alpha,1-\alpha$ 分位数预测 $r_L,r_U$.

实验出来就是，用比worst case短得多的区间长度获得了类似的coverage，区间长度和coverage都只比oracle劣了一点点。

## 5. Robustness under Purposive Sampling

额，主要是数据检验。





















