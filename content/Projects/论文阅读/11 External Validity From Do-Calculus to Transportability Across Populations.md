---
title: External Validity From Do-Calculus to Transportability Across Populations
date: 2026-12-12
---

[论文地址](https://arxiv.org/abs/1503.01603)

 2014 年 11 月发表在 Statistical Science

 Judea Pearl:  UCLA 计算机科学系教授， 2011 年图灵奖得主、美国国家科学院及国家工程院院士。

 Elias Bareinboim：目前 哥伦比亚大学计算机科学系终身教职副教授，上者是这位的博导。

## 1. INTRODUCTION: THREATS VS.  ASSUMPTIONS

叽里咕噜说啥呢。

## 2. PRELIMINARIES: THE LOGICAL FOUNDATIONS OF CAUSAL INFERENCE

### 2.1 Causal Models as Inference Engines

Will consider nonparametric Structural Equations Models (SEM)

view causal modeling as an inference engine that takes three inputs and produces three outputs.

+ I-1: a set $A$ of assumptions and a model $M_A$(takes the form of a diagram or a set of unspecified functions, e.g. $Z\to X\to Y$).
+ I-2: a set $Q$ of queries. e.g. what is the effect treatment of $X$ on outcome $Y$.
+ I-3: a set $D$ of data.
+ O-1: A set of $A^*$ of logical implications of $A$ (without data)
+ O-2: A set $C$ of data-dependent claims(also using $A$).
+ O-3: A list $T$ of testable implications of $A$ and a degree $g(T_i), T_i\in T$ measures how data agrees with each of those implications.(of course when $g$ is low, we may suspect the correctness of $A$)

### 2.2 Assumptions in Nonparametric Models

**Definition 1** （Structural equation model SEM）

+ A set $U$ of exogenous variables. The model will not explain how to generate these variables, i.e. factors outside the model.
+ A set $V=\{V_1,\cdots,V_n\}$ of endogenous variables. Each of these variables is functionally dependent on some subset $PA_i$ (parent) of $U\cup V$.
+ A set $F$ of functions $\{f_1,\cdots,f_n\}$ determines the value of $V_i\in V$ via $v_i=f_i(pa_i,u)$.
+ A joint probability distribution $P(u)$ over $U$.

 We may be able to identify a causal effect without ever identifying the underlying causal model itself.

(this distinguishes the partial specified model and fully specified model, that is, whether we have the full information about $F$ and $U$)

### 2.3 Representing Interventions, Counterfactuals  and Causal Effects

Consider a model
$$
\begin{cases}
z=f_Z(u_Z)\\
x=f_X(Z,u_X)\\
y=f_Y(x,u_Y)
\end{cases}
$$
Apply an operation $do(X=x_0)$ means turn the model into
$$
\begin{cases}
z=f_Z(u_Z)\\
x=x_0\\
y=f_Y(x,u_Y)
\end{cases}
$$
Define
$$
P_M(y|x)=P_{M_x}(y|do(x))
$$
An example: in causal inference, X means covariates. given ATE, do(x) means CATE.

### 2.4 Identification, d-Separation and Causal  Calculus

**Definition 2 (Identifiability)** A causal query $Q(M)$ is identifiable if given a set of assumptions $A$, if for any two fully specified models $M_1$ and $M_2$ with $P(M_1)=P(M_2)$ we have $Q(M_1)=Q(M_2)$.

Pearl 以前的论文研究过，query形如 do(X=x) 的时候，有算法可以判定一个query是否可识别。

**Definition 3 (d-separation)** A set $S$ of nodes is said to block a path $p$ if either

1. $p$ contains at least arrow-emitting (emit:发射) that in $S$

2. $p$ contains at least one collision(路径上，相邻的节点都指向自己)that is outside $S$ and has no descendant(后代) in $S$.

If $S$ blocks all paths from set $X$ to set $Y$, it is said to "d-separate $X$ and $Y$". It can be shown shat if $X,Y$ are d-separated by $S$, then $X\perp Y|S$.

这个定义的意思是，如果我知道 $S$，目标是图上的两个统计变量 $X,Y$（path的两段），想问已知 $S$ 的情况下再知道 $X$ 能否为 $Y$ 提供更多的信息。d-separation的意思是不能。

一些例子：

1. Chain：$\text{学习时长}\to\text{知识掌握程度}\to\text{考试成绩}$，记为 $X\to Z\to Y$.不知道 $Z$ 的时候，我们倾向于给更高的 $X$ 预测更高的 $Y$，因为更高的 $X$ 通常有更高的 $Z$；但是知道 $Z$ 的时候，$X$ 对预测 $Y$ 就没有帮助了。
2. Fork：$\text{冰激凌销量}\leftarrow \text{气温}\rightarrow{游泳人数}$，记为 $X\leftarrow Z\rightarrow Y$. 不知道 $Z$ 的时候，$X$ 很高我们会倾向于 $Z$ 很高，从而预测 $Y$ 很高；知道 $Z$ 的时候，$X$ 对 $Y$ 的预测没有帮助。这就是定义的时候path是无向的原因。
3. Collider：$\text{骰子1}\rightarrow \text{点数和}\leftarrow\text{骰子2}$，记为 $X\rightarrow Z\leftarrow Y$.不知道 $Z$ 的时候，$X$ 对预测 $Y$ 没有任何帮助；知道  $Z$ 之后，给定 $X$ 就能算出 $Y$。所以上面collider的准则不太一样。

### 2.5 The Rules of do-Calculus

Let $X,Y,Z,W$ be disjoint sets of nodes in a causal DAG.

notation:

$G_{\bar{X}}$: $G$ delete all edges pointing to nodes in $X$.

$G_{\underline{X}}$: $G$ delete all edges emerging from nodes in $X$.

Three rules:

+ $P(y|do(x),z,w)=P(y|do(x),w)$ if $(Y\perp Z|X,W)_{G_{\bar{X}}}$.（do(X)在图上的体现就是 $\bar{X}$，切断所有入边）
+ $P(y|do(x),do(z),w)=P(do(x),z,w)$ if $(Y\perp Z|X,W)_{G_{\bar{X}\underline{Z}}}$（do(Z)导致指向 $Z$ 的从 $Z$ 出发的path被切断，不do就不切这些边，所以需要把这些边切了去判断）
+ $P(y|do(x),do(z),w)=P(y|do(x),w)$ if $(Y\perp Z|X,W)_{G_{\bar{X}\bar{Z(W)}}}$ where $Z(W)$ denotes Z-nodes that has no ancestor in $W$.

有研究指出，query $P(y|do(x))$ identifiable当且仅当可以通过上面三条rule消去 $do$。

## 3. INFERENCE ACROSS POPULATIONS:  MOTIVATING EXAMPLES

Assume we do a RCT in LA(Los Angeles), $X$: treatment, $Y$: outcome, $Z$: covariates. $P$ be the distribution of $(X,Y,Z)$ in LA and $P^*$ be the distribution of $(X,Y,Z)$ in NYC(New York City). Want to estimate $P^*(y|do(x))$.

A useful formula
$$
P^*(y|do(x))=\sum_{z} P^*(y|do(x),z)P^*(z|do(x))
$$
Two problems:

+ can we replace the first term by $P(y|do(x),z)$?
+ can we get the second term from observational data from NYC?

**Example1** causal structure: $Z\to X,Z\to Y,X\to Y,X\leftarrow U\rightarrow Y$ where $U$ is the unobserved confounder.

因为观察到 $P(z)\not=P^*(z)$.

经典的transportability假设是
$$
P^*(y|do(x),z)=P(y|x,z)
$$
同时 $z$  不受 $x$ 影响。所以 $P^*(z|do(x))=P^*(z)$.全部带入就可以得到transport formula.

**Example2** set $A=age$. causal structure: $A\to X,Y,Z; X\to Y$ （$A$: unobserved。例如通过测量语言能力  $Z$ 来反推 $A$）。如果我们观察到 $P(z)\not=P^*(z)$，如何解释？我们还应该IPW加权吗？

Case1：两个城市年龄结构相同，$P(A)=P^*(A)$ 但是 $P(z|A)\not=P^*(z|A)$. 例如，NYC的居民在更小的年龄就拥有更好的语言能力。如果两个城市只有语言能力的分布发生了变化而年龄分布没有变化，那么正确的transport formula是
$$
P^*(y|do(x))=P(y|do(x))
$$
如果按照语言能力加权，经过一些do-calculus我们可以得到
$$
P^*(y|do(x),z)=\sum_a P(y|do(x),a)P^*(a|z)
$$

$$
P(y|do(x),z)=\sum_a P(y|do(x),a)P(a|z)
$$

只要 $P(a|z)\not=P^*(a|z)$ ，两座城市的CATE就不一定相同。重加权反而引入误差。

Case2：两个城市年龄结构不同，$P(A)\not=P^*(A)$ 但是 $P(z|A)=P^*(z|A)$. 此时由于 $Z$ 只是proxy，相同的 $z$ 也可能给出不同的年龄，因此不管是否重加权，公式都未必能直接使用。

**Example3** causal structure: $X\to Z\to Y; X\to Y; X\leftarrow U\rightarrow Y$ 。例如，$X$ 是某种药物，$Z$ 是服药后的胆固醇水平，$Y$ 是是否患心脏病。

此时使用（from do-calculus） $P^*(y|do(x),z)=P(y|do(x),z), P^*(z|do(x))=P^*(z|x)$.

现实应用：假设进行过一次长期RCT测量了 $P(y,z|do(x))$。后来人们开始服用别的降胆固醇药物。现在希望评估让现在的人服用原来药物对心脏病的影响（使用其他的药可能导致原来的药效变化）。重新RCT的成本很高，但是重新测胆固醇的成本很低。在这个causal structure成立的时候我们只需要在新的population中进行observational study估计  $P^*(z|x)$，再结合旧实验的 $P(y|do(x),z)$就可以得到 $P^*(y|do(x))$。

## 4. FORMALIZING TRANSPORTABILITY

### 4.1 Selection Diagrams and Selection Variables













