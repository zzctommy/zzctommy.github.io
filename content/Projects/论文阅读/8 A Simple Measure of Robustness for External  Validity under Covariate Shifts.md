---
title: 8 A Simple Measure of Robustness for External  Validity under Covariate Shifts
date: 2026-12-04
---

[论文地址](https://arxiv.org/abs/2112.09259)

初稿2021.5，这篇论文今年被 Econometrica 接收，但所查官方记录尚未列出正式卷期、页码或论文 DOI

 Spini 目前是英国 University of Bristol 经济学院 assistant professor

---

## 1 Introduction

有些政策在实验环境中显示有效，但是真正投入使用之后并没达到预期效应。人们希望有方法来衡量政策从实验环境到真实环境之后的鲁棒性。

抽样不确定性：由方差刻画。

人群改变带来的不确定性：作者在这篇文章提出新的指标 $\delta^*$ 刻画协变量分布要改变多少才可以让inference失效。

作者以健康保险政策为例：Oregon实验发现相关干预增加了医疗服务使用、减轻了经济压力。但另一个地区的人群可能更年轻、更健康，因而不能直接把Oregon的平均效果照搬过去。 

## 2 A robustness metric for covariate shifts

作者希望找到

(i) 违反目标：$ATE>\hat{\tau}$.

(ii) 距离实验数据最接近（用KL范数刻画）

的分布，称为 least-favorable distribution.

### 2.1 Set-up and Preliminaries

$Y_d$ potential outcome under binary treatment $d$, treatment status $D\in\{0,1\}$ and $Y=DY_1+(1-D)Y_0$.

Covariates $X=(X_c,X_e)\in\mathcal{X}$, $X_c$ 其他地区人口统计就能获得的数据，$X_e$ 为实验特有需要统计的协变量。

例如 $X_c$ 包括种族、性别、年龄、教育程度；$X_e$ 为健康指标。

propensity score $\pi(x)=\mathbb{P}[D=1|X=x]$.

$P_X$

**Assumption1** unconf. and overlap
$$
Y(0),Y(1)\perp D|X\quad and\quad 0<\epsilon\le \pi(x)\le 1-\epsilon<1
$$
$F_X$ 表示实验人群中协变量 $X$ 的分布。

$ATE(F_X)=\int_{\mathcal{X}}\tau_{F_X}(x)dF_X(x)$ where $\tau(x)$ is CATE.

$\tau_{F_X}$ 被非参数识别：$\gamma_1(X):=\mathbb{E}[Y|D=1,X=x]$ and $\gamma_0(X):=\mathbb{E}[Y|D=0,X=x]$ 

加入 $F_X$ 这个下标是因为，如果把 $F_X$ 变成 $F_X'$（更具体地，换个实验环境），CATE可能会改变。

**Assumption2** Covariate shift

Let $X'$ denote the covariates in new environment. Then

(i) $F_{Y'_d|X'}(x)=F_{Y_d|X}(x)$ for $d\in\{0,1\},x\in\mathcal{X},y\in\mathcal{Y}_d,\forall X'$.

(ii) $\mathcal{X}'\subset\mathcal{X}$.

也就是换环境之后，给定同样的 $x$，CATE保持不变，允许改变的只有covariates的占比。

Under this assumption $ATE(F_X)=\int_{\mathcal{X}}\tau(x)dF_X(x)$

**Definition2.1** KL-divergence: Given two distributions $F_X,F_X'$
$$
D_{KL}(F_X'||F_X):=\int_{\mathcal{X}}\log \left(\frac{dF_X'}{dF_X}(x)\right)\frac{dF_X'}{dF_X}(x)dF_X(x)=\int_{\mathcal{X}}\log \left(\frac{dF_X'}{dF_X}(x)\right)dF'_X
$$
Why KL?

1. 我们考虑的是所有分布中最近的那一个，所以度量的复杂度不应当小于分布的复杂度，所以人们应该关注非参数度量，也就排除了Mahalanobis型的距离（$d(G,F)=\sqrt{(\mathbb{E}G-\mathbb{E}F)^T\Sigma^{-1}(\mathbb{E}G-\mathbb{E}F)}$, $\Sigma$ 正定）

2. IPM（integral probability metric）：给定函数集合 $\mathcal{H}$ 
   $$
   d_{\mathcal{H}}(G,F)=\sup_{h\in \mathcal{H}} \left|\mathbb{E}_G|h(x)|-\mathbb{E}_F|h(x)|\right|
   $$
   例如，total variation metric $d_{TV}$ 。

   例如，MMD（maximum mean discrepency）$U,U'\sim G$, $V,V' \sim F$ ，随机变量独立. 给定正定对称kernel  $k$.
   $$
   MMD_k^2(G,F)=\mathbb{E}[k(U,U')]+\mathbb{E}[k(V,V')]-2\mathbb{E}[K(U,V)]
   $$

3. Wasserstein：首先指定协变量空间中的距离 $\rho$，
   $$
   W_p(G,F)=[\inf_{\pi\in\Pi(G,F)}\int\rho(x,y)^pd\pi(x,y)]^{1/p}=\inf_{U\sim G,V\sim F}\mathbb{E}[\rho(U,V)^p]^{1/p}
   $$
   排除这类距离的原因是它依赖协变量空间的尺度。把所有数据乘一个常数，距离也会跟着乘常数，不符合需求。

4. $\phi$-divergence: $G<<F$, set $r(x)=\frac{dG}{dF}(x)$, take convex function $\phi:\mathbb{R}_{\ge 0}\to \mathbb{R}\cup\{+\infty\}$ satisfies $\phi(1)=0$, define $D_{\phi}(G||F)=\int \phi(r(x))dF(x)$.

   例如，Poisson $\chi^2$ ：$\phi(t)=(t-1)^2$.

   例如，Hellinger：$\phi(t)=\frac{1}{2}(\sqrt{t}-1)^2$.

   例如，KL：$\phi(t)=t\log t-t+1$.（本来是 $t\log t$，但是加上 $1-t$ 期望是 $0$，这样才有 $\phi$ 非负，在 $1$ 处为 $0$ 的性质）

   这一类距离在可逆测度变换下保持不变，是作者需要的性质。

5. 最后在没排除的距离中（IPM和各种 $\phi$-divergence）选择KL距离，是因为它具备一个优势（便于后面计算，线性的链式法则）
   $$
   D_{KL}(G_X||F_X)=D_{KL}(G_{X_c}||F_{X_c})+\int D_{KL}(G_{X_e|X_c=x_c}||F_{X_e|X_c=x_c})dG_{X_c}(x_c)
   $$
   因为
   $$
   \log\frac{g(x_c,x_e)}{f(x_c,x_e)}=\log \frac{g(x_c)}{f(x_c)}+\log\frac{g(x_e|x_c)}{f(x_e|x_c)}
   $$
   两边condition on $G_X$ 积分。

### 2.2 The policy-maker’s problem: quantifying robustness

Consider a claim $ATE>\tilde{\tau}$, usually $\tilde{\tau}=0$.

**Definition2.2** $\delta^*(\tilde{\tau})=\inf_{F'_X}D_{KL}(F'_X|| F_X)$ where $P'_X<< P_X$ and $P'_X(\chi)=1$.

