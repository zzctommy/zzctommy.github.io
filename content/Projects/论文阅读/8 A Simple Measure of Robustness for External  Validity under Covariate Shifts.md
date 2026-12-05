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

### 2.3 A closed form solution for quantifying robustness

**Assumption3** CATE is $P_X$-essentially buonded. i.e. exists $M>0$ s.t. $P_X(|\tau(X)|\le M)=1$.

Note that if $P_X'<<P_X$, then assumption3 holds for $P_X'$(just by definition).

**Assumption4** (Non-emptiness) $\mathcal{F}:=\{F_X' s.t. P_X'<<P_X\}$. $L(F_X):=\int_{\mathcal{X}}\tau(X)dF_X(x)$. We require $\tilde{\tau}\in Int(L(\mathcal{F}))$.（hope $L(F_X')<\tilde{\tau}$, not only $\le$）

**Theorem2.1**(closed form solution) Let Assumptions 1-4 hold. $ATE(F_X)>\tilde{\tau}$.

(i) The constrained problem
$$
\inf_{F_X':P_X'<<P_X,P_X'(\mathcal{X})=1}D_{KL}(F_X'||F_X)\quad s.t. \quad \int_{\mathcal{X}}\tau(x)F_X'(x)\le \tilde{\tau}
$$
 attains a minimun at $F_X^*$, uniquely characterized $P_X$-a.s. by
$$
\frac{dF^*_X}{dF_X}(x)=\frac{\exp(-\lambda(\tau(x)-\tilde{\tau}))}{\int_{\mathcal{X}}\exp(-\lambda(\tau(x)-\tilde\tau))dF_X(x)}
$$
where $\lambda$ is the unique Lagrangian multiplier defined by the equation
$$
\int_{\mathcal{X}}\exp(-\lambda(\tau(x)-\tilde\tau))(\tau(x)-\tilde{\tau})dF_X(x)=0
$$
(ii) The robust metric $\delta^*(\tilde{\tau})$ is finite and given by
$$
\delta^*(\tilde\tau)=D_{KL}(F_X^*||F_X)=-\log\left(\int_{\mathcal{X}}\exp(-\lambda(\tau(x)-\tilde\tau))dF_X(x)\right)
$$
sketch of proof:

$r(x):=dF_X'/dF_X(x)$ then $r(x)\ge 0, \mathbb{E}[r(x)]=1$.（$\mathbb{E}=\mathbb{E}_{F_X}$）

ATE约束条件等价于 $\mathbb{E}[r(X)(\tau(X)-\tilde{\tau})]\le 0$.

原问题变为
$$
\inf_{r}\mathbb{E}[r(X)\log r(X)]\quad s.t.\quad r\ge 0, \mathbb{E}[r(X)]=1,\mathbb{E}[r(X)(\tau(X)-\tilde{\tau})]=0
$$
构造拉格朗日量
$$
\mathcal{L}(r,\lambda,\eta)=\mathbb{E}[r\log r]+\lambda\mathbb{E}[r(\tau-\tilde{\tau})]+\eta(\mathbb{E}[r]-1), \lambda\ge 0,\eta\in\mathbb{R}
$$
关于 $r$ 求导（固定在某一个点 $x$，逐点最小化）
$$
\log r+1+\lambda(\tau-\tilde{\tau})+\eta
$$
令其为 $0$ 得到 $r(x)=e^{-1-\eta} e^{-\lambda(\tau(x)-\tilde{\tau})}$.

调整 $\eta$ s.t. $\mathbb{E}[r]=1$ 得到 $r_{\lambda}(x)=\frac{e^{-\lambda(\tau(x)-\tilde{\tau})}}{\mathbb{E}[e^{-\lambda(\tau(x)-\tilde{\tau})}]}$.

还希望 $\mathbb{E}[r_{\lambda}(X)(\tau(X)-\tilde{\tau})]=0$, equivalently, $\mathbb{E}[(\tau(X)-\tilde{\tau})e^{-\lambda(\tau(X-\tilde{\tau}))}]=0$.

### 2.4 Benchmarking and interpreting robustness

当人们算完 $\delta^*(\tilde{\tau})$ 之后，如何理解其大小？

如果想要从实验地区推广到目标地区，目标地区的协变量会更少。

**Proposition 2.1** Let $X=(X_c,X_e)$. Then for any two distributions $F,G$
$$
D_{KL}(G_X||F_X)=D_{KL}(G_{X_c}||F_{X_c})+\mathbb{E}_{G_{X_c}}[D_{KL}(G_{X_e|X_c}||F_{X_e|X_c})]\ge D_{KL}(G_{X_c}||F_{X_c})
$$
然后就是因果推断经典问题，我需要假设未知量的大小。Assume
$$
D_{KL}(G_X||F_X)=(1+\kappa)D_{KL}(G_{X_c}||F_{X_c})
$$
从 $X_c$ 计算RHS，通过 $\kappa$ 转移到 LHS，将会判断 $\kappa=0,0.2,1$ 时能否推翻结论来决定政策能否推广，但是对 $\kappa$ 怎么取，没有任何办法。

## 3 Estimation and Asymptotic Results

data $W=(Y,D,X)$.

Define parameter $\theta_0=(\nu_0,\lambda_0)^T\in\mathbb{R}^2$ ($0<\nu_0\le 1$) s.t.
$$
\mathbb{E}[g(W,\theta,\tau)]=\mathbb{E}\begin{bmatrix}\exp(-\lambda_0(\tau_0(X)-\tilde{\tau}))-\nu_0\\ \exp(-\lambda_0(\tau_0(X)-\tilde{\tau}))(\tau_0(X)-\tilde{\tau})\end{bmatrix}=\begin{bmatrix}0\\0\end{bmatrix}
$$
下标 $0$ 表示真实值。

Then $\delta^*=-\log \nu_0$.

一个直接的方法是，先identify $\hat{\tau}$ 再用上面的等式解 $\nu,\lambda$.

但是上面的矩条件没有Neyman-orthogonality：
$$
\frac{d}{dt}g_1(W,\theta_0,\tau_0+th)|_{t=0}=-\lambda_0\mathbb{E}[h(X)\exp(-\lambda_0(\tau_0(X)-\tilde{\tau}))]
$$
一般不是 $0$.

**Proposition3.1** 计算了nonparametric influence function based on $g(\cdot)$。但是我好生气啊，没看懂陈述（influence function）问了AI，他用的定义居然和我前段时间看的Tsiatis的定义还不一样。半参这么乱的吗，没有统一的定义作者还不把他的定义写出来。。。

作者的定义：取另一个分布 $H$，沿着 $F_t=(1-t)F_0+tH$ 扰动 $F_0$，influence function $\phi$ 满足（在某些正则性下）
$$
\frac{d}{dt} T_{\theta}(F_t)|_{t=0}=\int\phi(w,\theta,\gamma_0,\alpha_0) dH(w)
$$
作者prop计算出
$$

\begin{aligned}
\phi(w,\theta,\gamma_0,\alpha_0)
={}&
\begin{pmatrix}
-\lambda e^{-\lambda(\tau_0(x)-\tilde\tau)}\\[1mm]
e^{-\lambda(\tau_0(x)-\tilde\tau)}
[1-\lambda(\tau_0(x)-\tilde\tau)]
\end{pmatrix}\\
&\quad\times
\left[
\frac{d}{\pi_{F_0}(x)}
\bigl(y-\gamma_{1,F_0}(x)\bigr)
-
\frac{1-d}{1-\pi_{F_0}(x)}
\bigl(y-\gamma_{0,F_0}(x)\bigr)
\right],
\end{aligned}
$$
其中参数 $\alpha_0=\alpha_{F_0}=(\frac{1}{\pi_{F_0}(x)},\frac{1}{1-\pi_{F_0}(x)})$.

**Proposition3.2** The de-biased function 
$$
\psi(w,\gamma,\theta,\alpha)=g(w,\theta,\gamma)+\phi(w,\theta,\gamma,\alpha)
$$
is Neyman orthogonal.

Note $\mathbb{E}_{F_0}[\psi(w,\theta,\gamma_0,\alpha_0)]=0$, the GMM(generalized moment method, 通过满足某个期望等式来给出estimator) and K-fold cross-fitting gives
$$
\hat\psi(\theta,\hat\gamma,\hat\alpha)=\frac{1}{K}\sum_{k=1}^K\frac{1}{|I_k|}\sum_{i\in I_k}(g(W_i,\theta,\hat{\gamma}_{-k})+\phi(W_i,\theta,\hat{\gamma}_{-k},\hat\alpha_{-k}))
$$

$$
\hat{\theta}=\arg\min_{\theta\in\Theta} \hat\psi(\theta,\hat\gamma,\hat\alpha)
$$

**Assumption5** For any $k$, $||\hat\gamma_{-k}-\gamma_0||^2_{L^2}=o_P(n^{-1/4})$ and $||\hat\alpha_{-k}-\alpha_0||^2_{L^2}=o_P(1)$.

许多机器学习方法可以给出assumption5。例如lasso，random forest，boosting，neural nets等。

**Theorem3.1** Let assumptions 1-5 hold. Then
$$
\sqrt{n}(\hat{\theta}-\theta_0)\overset{d}{\to}N(0,S) \quad with\quad S=G^{-1}\Omega (G^{-1})^T
$$

$$
G:=\mathbb{E}[D_{\theta}\psi(w,\theta_0,\gamma_0,\alpha_0)],\Omega:=\mathbb{E}[\psi(w,\theta_0,\gamma_0,\alpha_0)\psi(w,\theta_0,\gamma_0,\alpha_0)^T]
$$

where $D_{\theta}$ is Jacobian.

**Corollary 1** Let $\hat{\delta^*}=-\log(\hat\nu)$ then
$$
\sqrt{n}(\hat{\delta^*}-\delta^*)\overset{d}{\to}N(0,S_{11}/\nu_0^2)
$$

### 3.1 Reporting features of the least-favorable distribution

额，非常技术性的东西，基本就是theorem3.1的推广。

## 4 Empirical Application

2008.3-2008.9 Organ州通过抽签向符合条件的人提供参与医疗保险的机会。由于中签者不一定参保，作者关心的是ITT：获得参保机会对ATE的影响。

研究者统计的协变量为6个二元协变量，从而 $|\mathcal{X}|=64$。剩下的就是用前三章的方法算一些指标。

 















