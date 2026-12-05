---
title: 9 Beyond reweighting On the predictive role of covariate shift in effect generalization
date: 2026-12-05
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



















