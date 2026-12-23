# 第8章 声—流—固耦合的建模与求解

> **编号说明：** 本章公式与图统一按“8.x”编号。`validation/coupling_validation.md` 中引用的“Chap. 6, Eq. 6.51a”即本章式(8.43)。

[返回第7章耦合总览](Chap7-flow-structure-heat.md)

前面各章分别建立了流场、结构和声场的求解器。本章要回答的问题是：**当这三个场互相影响时，谁把什么数据、在什么时刻、用什么方式交给谁。** 三条耦合路径见图8.1。

![流场、结构与声场的三条耦合路径](figures/chap8/fig8-01-coupling-overview.svg)

**图8.1** 流—声—固耦合的三条路径。路径①是单向的体积型耦合；路径②和③是双向的界面型耦合，其中③还要移动流体网格。

## 本章学习路线

本章按“先通用方法，后具体耦合；先简单，后复杂”的顺序组织：

| 节 | 内容 | 要解决的问题 |
|---|---|---|
| 8.1 | 耦合问题的描述 | 有哪些耦合路径、用什么记号 |
| 8.2 | 分区耦合的通用方法 | 一个时间步怎样迭代、怎样传数据、怎样判断收敛 |
| 8.3 | 流—声耦合 | 单向、体积映射（最简单） |
| 8.4 | 固—声耦合 | 双向、固定网格、线性 |
| 8.5 | 流—固耦合 | 双向、动网格、非线性（最复杂） |
| 8.6 | 多场联合与工程实现 | 三场怎样组合、代码怎样组织 |
| 8.7 | 验证算例 | 怎样确认耦合是对的 |
| 8.8 | 后处理、能量与常见错误 | 出了问题查什么 |

阅读 8.3—8.5 时，请始终对照 8.2 节的通用流程：三种耦合只是“界面量是什么、子域是谁”不同。

## 8.1 耦合问题的描述

### 8.1.1 谁给谁什么

| 路径 | 传递的量 | 传递方式 | 方向 | 章节 |
|---|---|---|---|---|
| 流 → 声 | 背景密度 $\rho_0$、声速 $c_0$、流速 $\mathbf U_0$，以及声源 | 体积映射（两套网格覆盖同一区域） | 单向 | 8.3 |
| 结构 → 声 | 界面法向加速度 | 界面映射 | 与下一行组成双向 | 8.4 |
| 声 → 结构 | 界面声压载荷 $-p'\mathbf n_s$ | 界面映射 | | 8.4 |
| 流 → 结构 | 压力与黏性面力 $\boldsymbol\sigma_f\mathbf n_s$ | 界面映射 | 与下一行组成双向 | 8.5 |
| 结构 → 流 | 界面位移和速度（驱动动网格） | 界面映射 + 网格光顺 | | 8.5 |

两个常见的简化理由：

- **流—声通常是单向的。** 低马赫数下声压扰动比水动力量小几个量级，对平均流的反作用可以忽略。
- **并非所有路径都要保留。** 刚性结构的流致噪声可略去结构变形；静止介质中的小振幅振动只需固—声耦合。取舍依据是耦合强度和时间尺度，而不是软件里有没有对应模块。

热效应（共轭传热、热应力）见第7章，核热耦合见第9章。本章只在声速 $c_0(T)$ 处用到温度。

### 8.1.2 记号与符号约定

耦合程序中最常见的错误是法向和正负号，先把约定固定下来。

| 记号 | 含义 |
|---|---|
| $\Gamma$ | 两个子域的公共界面 |
| $\mathbf n_f$、$\mathbf n_a$ | 流体域、声学域的**外**法线（指向结构内部） |
| $\mathbf n_s$ | 结构的**外**法线，$\mathbf n_s=-\mathbf n_f=-\mathbf n_a$ |
| $P$ | 流场求解器给出的水动力压力（不可压背景场） |
| $p'$ | 声压扰动；**$P$ 与 $p'$ 是两个不同的量** |
| $\boldsymbol\sigma_f=-P\mathbf I+\boldsymbol\tau$ | 流体应力张量 |
| $\mathbf d$、$\dot{\mathbf d}$、$\ddot{\mathbf d}$ | 结构位移、速度、加速度 |

由作用与反作用定律，作用在结构表面单位面积上的力是 $\boldsymbol\sigma_f\mathbf n_s=(P\mathbf I-\boldsymbol\tau)\mathbf n_f$。代码中按后一种写法计算。

### 8.1.3 单向、松耦合、紧耦合与整体耦合

| 策略 | 一个时间步内怎样交换数据 | 优点 | 代价或风险 |
|---|---|---|---|
| 单向耦合 | 只沿一个方向传一次 | 简单、便宜 | 没有反馈；外迭代再多也不会变成双向 |
| 双向松耦合（显式分区） | 每步交换一次 | 可直接复用独立求解器 | 时间滞后、界面能量误差、强耦合时失稳 |
| 双向紧耦合（隐式分区） | 每步反复交换直到界面残差收敛 | 时间层一致，适合强耦合 | 每步多次求解子域 |
| 整体耦合 | 所有未知量放进一个方程组 | 没有分区迭代 | 矩阵大、非对称，软件开发量大 |

“紧耦合”指时间层内结果自洽，“整体耦合”指代数系统的组织方式，两者不是同义词。整体耦合也不保证总时间更短：应比较达到同样界面残差和精度所需的总成本。本课程代码采用**分区法**。

### 8.1.4 子域求解器与变量位置

| 子域 | 控制方程 | 离散与变量位置 | 代码模块 |
|---|---|---|---|
| 流体 $\Omega_f$ | Navier–Stokes（及能量方程） | 单元中心 FVM，SIMPLE（第3章） | `SimpleSolver` |
| 结构 $\Omega_s$ | 线弹性/热弹性静力与动力 | 节点中心中位对偶 FVM（第4章） | `ElasticSolver` |
| 声场 $\Omega_a$ | 含平均流的声学波动方程 | 节点中心中位对偶 FVM，$p'$ 在节点、背景量在单元（第5章） | `AcousticSolver` |

因为流场把变量放在单元中心，而结构和声场放在节点，即使两套网格在界面上完全重合，也需要做数据映射（8.2.5节）。

## 8.2 分区耦合的通用方法

本节与具体物理无关。理解了这一节，后面三种耦合就只是“填空”。

### 8.2.1 把耦合写成界面方程

设各子域的离散方程为

$$
\mathbf R_m(\mathbf q_m;\ \mathbf q_{\setminus m})=\mathbf 0,
\qquad m\in\{f,s,a\},
\tag{8.1}
$$

其中 $\mathbf q_m$ 是子域 $m$ 的全部未知量，$\mathbf q_{\setminus m}$ 是其他子域对它的输入。整体法把这些方程联立求解；分区法则注意到：子域之间其实只通过**界面上的少量数据**相互作用。

选定一个界面变量 $\mathbf x$（本节中 $\mathbf x$ 不表示坐标）。“给定 $\mathbf x$，先解子域1，把结果传给子域2，再解子域2，得到一个新的 $\tilde{\mathbf x}$”可以看成一个算子：

$$
\tilde{\mathbf x}=\mathcal S_2\bigl(\mathcal S_1(\mathbf x)\bigr)\equiv\mathcal H(\mathbf x),
\qquad
\mathbf r(\mathbf x)=\mathcal H(\mathbf x)-\mathbf x .
\tag{8.2}
$$

耦合收敛就是找到使残差 $\mathbf r=\mathbf 0$ 的 $\mathbf x$。本课程代码中的选择是：

| 耦合 | 界面变量 $\mathbf x$ | 子域1 $\mathcal S_1$ | 子域2 $\mathcal S_2$ |
|---|---|---|---|
| 流—固 | 界面位移 $\mathbf d_\Gamma$ | 在由 $\mathbf x$ 决定的网格和壁面速度下解流场，输出面力 | 由面力解结构，输出位移 |
| 固—声 | 界面声压 $p'_\Gamma$ | 由 $\mathbf x$ 作载荷解结构，输出加速度 | 由加速度解声场，输出声压 |

### 8.2.2 一个时间步的六个步骤

紧耦合分区法推进 $t_n\to t_{n+1}$ 的流程见图8.2。

![分区耦合一个时间步的流程图](figures/chap8/fig8-02-partitioned-time-step.svg)

**图8.2** 分区紧耦合一个时间步的通用流程，右侧给出两个实例。

1. **保存**两个子域在 $t_n$ 的全部历史量（场变量、时间历史；流体还包括网格节点、单元体积和扫过体积）。
2. **预测**界面量 $\mathbf x^0$，最简单的做法是取上一时间步的收敛值。
3. **回滚**到 $t_n$，以 $\mathbf x^k$ 为边界条件推进子域1。
4. **传递**子域1的输出（8.2.5节），推进子域2。
5. 取回子域2给出的 $\tilde{\mathbf x}$，计算残差 $\mathbf r^k=\tilde{\mathbf x}-\mathbf x^k$。
6. 若 $\lVert\mathbf r^k\rVert/\lVert\tilde{\mathbf x}\rVert<\varepsilon$ 则**接受**这一步；否则松弛得到 $\mathbf x^{k+1}$，回到第3步。

第3步的回滚最容易被遗漏：每次内迭代都是在**重新计算同一个时间步**。如果不回滚，第二次迭代就会从 $t_{n+1}$ 继续向前推进，时间被重复累加。

### 8.2.3 为什么直接来回交换会发散：附加质量

用一个单自由度例子说明。结构质量为 $m_s$，周围流体因结构加速而产生惯性反力 $-m_a\ddot d$（$m_a$ 称为附加质量），外力为 $F$：

$$
m_s\ddot d=F-m_a\ddot d
\quad\Longrightarrow\quad
\ddot d^{\,*}=\frac{F}{m_s+m_a}.
\tag{8.3}
$$

分区迭代的做法是：用上一次的加速度 $\ddot d^{\,k}$ 算流体力，再由结构算出新的加速度 $(F-m_a\ddot d^{\,k})/m_s$。把它与 $\ddot d^{\,k}$ 之差乘松弛因子 $\omega$ 加回去，误差 $e^k=\ddot d^{\,k}-\ddot d^{\,*}$ 满足

$$
e^{k+1}=\bigl[1-\omega(1+\mu)\bigr]e^{k},
\qquad \mu=\frac{m_a}{m_s}.
\tag{8.4}
$$

由此得到三个结论：

- 收敛条件是 $0<\omega<2/(1+\mu)$。不松弛（$\omega=1$）时，只要 $\mu>1$ 就发散。
- 这个发散与时间步长无关，**减小 $\Delta t$ 解决不了**。
- 最优值 $\omega_{\mathrm{opt}}=1/(1+\mu)$ 一次就收敛，但实际问题中 $\mu$ 是未知的。

轻结构配重流体（水中薄板、血管）时 $\mu\gg1$，这正是强耦合的典型情形。

### 8.2.4 固定松弛与 Aitken 动态松弛

固定松弛更新为

$$
\mathbf x^{k+1}=\mathbf x^{k}+\omega\,\mathbf r^{k}.
\tag{8.5}
$$

$\omega$ 太大会发散，太小则收敛很慢。Aitken 方法用最近两次残差自动估计 $\omega$：

$$
\omega_k=-\omega_{k-1}\,
\frac{(\mathbf r^{k-1})^{\mathrm T}(\mathbf r^{k}-\mathbf r^{k-1})}
{\lVert\mathbf r^{k}-\mathbf r^{k-1}\rVert_2^2}.
\tag{8.6}
$$

对上面的单自由度例子，把 $\mathbf r^{k}-\mathbf r^{k-1}=-(1+\mu)\,\omega_{k-1}\mathbf r^{k-1}$ 代入即得 $\omega_k=1/(1+\mu)$：Aitken 一步就找到了最优值（图8.3）。多自由度问题不能一步收敛，但仍远快于固定松弛。

![附加质量模型在不同松弛策略下的收敛历史](figures/chap8/fig8-03-added-mass-relaxation.svg)

**图8.3** 按式(8.4)与式(8.6)实际计算的迭代误差（$\mu=2$）。纵坐标下限截断在 $10^{-16}$。

代码实现（`AitkenRelaxation`）的细节：每个时间步开始时把 $\omega$ 重置为配置的初值（`coupling_relaxation`）；之后限制在 $[0.05,\,1.0]$；分母过小时保持上一次的值。更强的耦合问题可改用界面拟 Newton、Anderson 加速或整体 Newton 法。

### 8.2.5 界面数据怎样传递

两侧网格一般不匹配（节点不重合、疏密不同），传递必须遵守一条原则：**力按“积分守恒”传，运动按“插值”传**（图8.4）。

![非匹配界面上的载荷分配与运动插值](figures/chap8/fig8-04-interface-mapping.svg)

**图8.4** 非匹配界面的两类映射（两条线实际是重合的，图中为看清而分开画）。

**(1) 载荷传递（流体面或声学面 → 结构节点）。** 设流体侧界面边为 $f_j$（长度 $A_{f,j}$），结构侧界面边为 $e_i$（端点 $a_1,a_2$）。对每条结构边，只挑选法向相对（$\mathbf n_{f,j}\cdot\mathbf n_{s,i}<0$，用来区分薄板的两面）且间距足够小的流体边，把它投影到 $e_i$ 上得到重叠长度 $L_{ij}$ 和重叠段中点的局部坐标 $\xi_{ij}\in[0,1]$。曲线界面上投影长度之和未必恰好等于 $A_{f,j}$，因此按流体边归一化：

$$
\tilde L_{ij}=A_{f,j}\,\frac{L_{ij}}{\sum_{i'}L_{i'j}},
\qquad
\sum_i\tilde L_{ij}=A_{f,j}.
\tag{8.7}
$$

每个重叠段的力按结构边的线性形函数 $N_1=1-\xi$、$N_2=\xi$ 分给两个节点：

$$
\mathbf F_{a}=\sum_{e_i\ni a}\sum_j N_a(\xi_{ij})\,\mathbf t_j\,\tilde L_{ij}\,h,
\tag{8.8}
$$

其中 $\mathbf t_j$ 是流体边上的面力，$h$ 是二维厚度。两侧网格匹配时 $\tilde L_{ij}=A_{s,i}$、$\xi_{ij}=1/2$，退化为“每条边的力平分给两个端点”。

**守恒性。** 因为 $N_1+N_2=1$，对任意网格都有

$$
\sum_a\mathbf F_a=\sum_j\mathbf t_j A_{f,j}h ,
\tag{8.9}
$$

即**总力严格守恒**。当两侧界面几何重合（直线或共同折线）时，式(8.8)正是面力对结构形函数的精确积分，因而总力矩和虚功 $\sum_a\mathbf d_a\cdot\mathbf F_a=\int_\Gamma\mathbf d\cdot\mathbf t\,\mathrm d\Gamma$ 也精确守恒；两条曲线界面用不同折线逼近时，力矩和虚功只是近似守恒。

**(2) 运动传递（结构节点 → 流体或声学界面）。** 把目标点（流体节点或面心）投影到最近的、法向匹配的结构边上，线性插值：

$$
\mathbf d(\mathbf x_{f})=(1-\xi)\,\mathbf d_{a_1}+\xi\,\mathbf d_{a_2},
\tag{8.10}
$$

速度和加速度用同一公式。

**虚功共轭。** 理想情况下载荷映射应是运动映射的转置（$\mathbf F_s=\mathbf H^{\mathrm T}\mathbf F_f$），这样两侧算出的界面功相同。式(8.8)与式(8.10)在每条流体边都完整落在某一条结构边内时（匹配或嵌套网格）满足这一点；流体边跨过结构节点时，面心点值与该边上的平均值有 $O(h^2)$ 的差别。能量要求很高的长时间计算应检查这一项。

**(3) 体积传递（流场单元 → 声学单元或节点）。** 背景场是强度量，代码先找出包含目标点的源单元，再在该单元及其邻居间做反距离加权；落在源区域之外的点取缺省值。这种插值光滑但不严格守恒。需要守恒传递总量（如核热功率）时，应改用多边形裁剪的重叠面积映射（第9章）。

对滑移、接触或浸没边界，节点对应关系会不断变化，需要重新投影并处理空隙和穿透。

### 8.2.6 收敛判据与守恒检查

耦合是否收敛不能只看某个子域自己的残差。一般判据可写为各界面量相对残差的最大值：

$$
\eta_\Gamma=\max\left\{
\frac{\lVert\mathbf r_d\rVert}{d_{\mathrm{ref}}},\
\frac{\lVert\mathbf r_t\rVert}{F_{\mathrm{ref}}},\
\frac{\lVert\mathbf r_T\rVert}{T_{\mathrm{ref}}},\
\frac{\lVert\mathbf r_q\rVert}{q_{\mathrm{ref}}}
\right\}<\varepsilon .
\tag{8.11}
$$

本章代码只迭代一个界面变量（位移或声压），用 $\lVert\mathbf r^k\rVert/\lVert\tilde{\mathbf x}\rVert<$ `coupling_tolerance`，且至少迭代两次。参考值要避免在零位移、零载荷时出现除零。每个时间步结束还应检查：

- 各子域自身的残差（质量、动量、结构动力平衡、声学方程）；
- 界面总力（两侧之差）、总力矩和功率；
- 动网格的几何守恒与网格质量。

## 8.3 流—声耦合

流—声耦合是最简单的一类：数据只从流场流向声场，两套网格覆盖同一区域，不需要子迭代。难点不在数值迭代，而在**物理上把什么算作“流”、什么算作“声”**。

### 8.3.1 为什么要分解

低马赫数流动中，涡的尺度是 $L$，它辐射的声波波长约为 $L/M\gg L$；水动力压力脉动约为 $\rho U^2$，远场声压要小得多。用一套可压缩程序直接同时解析两者代价很高。分解法的思路是：先用不可压求解器得到流场，再以它为背景和声源，单独求解声学扰动。

可压缩流动的连续性与动量方程为

$$
\frac{\partial\rho}{\partial t}+\nabla\cdot(\rho\mathbf u)=0,
\tag{8.12}
$$

$$
\frac{\partial(\rho\mathbf u)}{\partial t}+\nabla\cdot(\rho\mathbf u\mathbf u)
=-\nabla p+\nabla\cdot\boldsymbol\tau+\rho\mathbf b .
\tag{8.13}
$$

状态关系写成 $p=p(\rho,S)$（$S$ 为熵），声速 $c^2=(\partial p/\partial\rho)_S$。理想气体 $c=\sqrt{\gamma R T}$；液体需用相应的状态方程，不能套用理想气体公式。

把瞬时量分解为背景场与声学扰动：

$$
\mathbf u=\mathbf U+\mathbf u',\qquad
p=P+p',\qquad
\rho=\rho_0+\rho',
\tag{8.14}
$$

其中 $\mathbf U$、$P$ 满足不可压方程（$\nabla\cdot\mathbf U=0$），$\rho_0$ 是背景密度。涡脱落引起的近场压力脉动主要属于 $P$；向远场传播的可压缩扰动才是 $p'$。

### 8.3.2 声学方程与声源

定义声学动量扰动

$$
\mathbf f=\rho\mathbf u-\rho_0\mathbf U=\rho'(\mathbf U+\mathbf u')+\rho_0\mathbf u'.
\tag{8.15}
$$

代入式(8.12)并利用 $\nabla\cdot\mathbf U=0$（$\rho_0$ 视为常数）：

$$
\frac{\partial\rho'}{\partial t}+\nabla\cdot\mathbf f=0 .
\tag{8.16}
$$

这里的关键假设是：**总压力的变化**（不只是 $p'$）与密度扰动等熵相关，

$$
\frac{\partial p'}{\partial t}+\frac{\partial P}{\partial t}=c_0^2\,\frac{\partial\rho'}{\partial t}.
\tag{8.17}
$$

两式联立得到一阶形式的声学连续性方程：

$$
\frac1{c_0^2}\frac{\partial p'}{\partial t}+\nabla\cdot\mathbf f
=-\frac1{c_0^2}\frac{\partial P}{\partial t}.
\tag{8.18}
$$

因此只要 $P$ 随时间变化，就**不能**再用 $p'=c_0^2\rho'$。

忽略黏性，从式(8.13)中减去背景场的动量方程，得到

$$
\frac{\partial\mathbf f}{\partial t}
+\nabla\cdot\bigl[\mathbf f(\mathbf U+\mathbf u')+\rho_0\mathbf U\mathbf u'\bigr]
=-\nabla p' .
\tag{8.19}
$$

**二阶形式。** 在静止均匀介质、小振幅的极限下 $\mathbf f\approx\rho_0\mathbf u'$。对式(8.18)求时间导数，减去式(8.19)的散度，再除以 $\rho_0$：

$$
\frac1{\rho_0c_0^2}\frac{\partial^2p'}{\partial t^2}
-\nabla\cdot\left(\frac1{\rho_0}\nabla p'\right)
=\underbrace{-\frac1{\rho_0c_0^2}\frac{\partial^2P}{\partial t^2}}_{\mathcal S_P} .
\tag{8.20}
$$

注意二阶形式的源项是 $P$ 的**二阶**导数，一阶形式（式(8.18)）的源项是**一阶**导数，两者不可混用。$P$ 定常时右端为零，回到经典波动方程，这是检查程序的基准。

有平均流时，代码在左端使用第5章式(5.227)的对流波动算子（相当于把 $\partial_t^2$ 换成 $(\partial_t+\mathbf U_0\cdot\nabla)^2$），并把 $\mathcal S_P$ 作为右端源。对强剪切、大马赫数、激波或显著熵波，这种分解不再可靠，应直接用可压缩方程或更完整的声扰动方程。

**固体壁面引起的声源。** 当主要噪声来自绕流物体上的脉动力时，可用紧致的 Curle 偶极子代替体源：

$$
\mathcal S_D=\nabla\cdot\left(\frac{\mathbf F_b'(t)\,G_\sigma(\mathbf x-\mathbf x_0)}{\rho_0}\right),
\tag{8.21}
$$

其中 $\mathbf F_b'$ 是流体作用在**物体**上的脉动合力，$G_\sigma$ 是归一化高斯核（符号约定与离散方法见第5.5.4节）。$\mathcal S_P$ 与 $\mathcal S_D$ 描述的物理过程有重叠，同一个声源不要用两种方式重复施加。

### 8.3.3 需要传递什么、怎样传递

流场向声学求解器传递三类数据（图8.5）。

![流场求解器向声学求解器传递的数据](figures/chap8/fig8-05-flow-acoustic-pipeline.svg)

**图8.5** 流—声耦合的数据通道。

| 数据 | 从流场的哪里来 | 给声学的哪里 | 配置项 |
|---|---|---|---|
| $\rho_0$、$\mathbf U_0$ | 单元中心密度和速度 | 声学单元（背景算子） | 总是传递 |
| $c_0$ | $\sqrt{\gamma RT}$（有能量方程时）或常数 | 声学单元 | `temperature_sound_speed`、`sound_speed` |
| $\mathcal S_P$ | 单元压力的三层时间差分 | 声学节点（乘对偶控制体面积） | `pressure_rate_source_scale` |
| $\mathbf F_b'$ | 指定壁面的压力与黏性力积分 | 紧致偶极子 | `dipole_patch` 等 |

压力二阶导数按

$$
\left.\frac{\partial^2P}{\partial t^2}\right|^{n+1}
\approx\frac{P^{n+1}-2P^{n}+P^{n-1}}{\Delta t^2}
\tag{8.22}
$$

计算，从第2个时间步起生效。偶极子载荷要先扣除时均值（固定给定的 `dipole_mean_force`，或运行中的滑动平均），否则恒定阻力会产生虚假源。注意 `pressure_rate_source_scale` 这个名字虽含 “rate”，实际乘在**二阶**导数源项上。

### 8.3.4 耦合算法

`coupling_type = flow_acoustic` 有两种运行方式。

**定常背景**（`transient_flow = false`）：

```text
求解定常流场
传递 rho0、c0、U0 到声学单元            （只做一次）
初始化声场并组装声学算子
对 n = 1 … N：声学推进一步
```

**瞬态同步**（`transient_flow = true`）：

```text
传递初始背景场，初始化声场
对 n = 1 … N（流场与声场用同一个 dt）：
    1. 流场推进一步
    2. 若 update_background：按设定间隔重新传递 rho0、c0、U0
    3. 由 P 的三层历史计算源项 S_P，映射到声学节点
    4. 若指定 dipole_patch：积分壁面力并扣除均值
    5. 声学推进一步
    6. 更新 P 的历史，确认流场时间步
```

这里不需要子迭代和松弛，因为没有反向作用。代码直接用瞬时流场作背景；若背景应代表时均流，应在流场侧先做时间平均。流场本身未收敛时，由它得到的源项没有意义。声学时间格式与稳定性见第5.3节和第5.6节。

### 8.3.5 声学人工边界

计算域是有限的，外边界必须让声波“出得去”。简单地令声压固定或法向梯度为零都会产生强反射。

**(1) 代码采用的特征吸收边界。** `AcousticSolver` 实现的是第5.4节的阻抗/吸收边界和含平均流的出射特征边界（式(5.258)）。它对垂直入射的平面波很好，对斜入射和近场仍有部分反射。在线化 Euler 方程中，边界法向的特征速度为 $U_n$（熵波、涡波）和 $U_n\pm c_0$（声波），边界条件必须与各特征的传播方向一致。

下面两种更高阶的方法**本课程代码尚未实现**，供扩展时参考。

**(2) Tam 辐射条件。** 利用远场渐近形式，对声学量 $\phi$ 写

$$
\left[\frac1{V(\theta)}\frac{\partial}{\partial t}+\frac{\partial}{\partial r}+\frac{d-1}{2r}\right]\phi=0,
\qquad d=1,2,3,
\tag{8.23}
$$

$r$ 是到声源参考点的距离，$(d-1)/(2r)$ 反映柱面波或球面波的几何扩散。均匀平均流下

$$
V(\theta)=\mathbf U\cdot\mathbf e_r+c_0\sqrt{1-M^2\sin^2\theta},
\tag{8.24}
$$

$\theta$ 是来流方向与径向 $\mathbf e_r$ 的夹角。出流边界上还有涡波和熵波穿出，压力与速度、密度要分别处理。Tam–Webb 的 DRP 差分格式是另一回事：它降低内部格式的色散，不是边界条件。

**(3) 完美匹配层（PML）。** 在物理域外加一层吸收层，频域上把导数做坐标伸缩：

$$
\frac{\partial}{\partial x_i}\to\frac1{s_i}\frac{\partial}{\partial x_i},
\qquad
s_i=1+\frac{\mathrm i\,\sigma_i(x_i)}{\omega}
\quad(\text{时间因子 }e^{-\mathrm i\omega t}).
\tag{8.25}
$$

若时间因子取 $e^{+\mathrm i\omega t}$，虚部反号。时域中引入辅助变量 $q_i$：

$$
\frac{\partial q_i}{\partial t}+\sigma_iq_i=\frac{\partial G'}{\partial x_i},
\tag{8.26}
$$

其中 $G'$ 为任一声学变量，原方程的空间导数项相应改用 $q_i$ 表达。吸收系数在界面处从零连续增加，

$$
\sigma_i=\sigma_{\max}\left(\frac{x_i-x_{i,0}}{L_i}\right)^{m},
\qquad
\sigma_{\max}\approx-\frac{(m+1)\,c_0\ln R}{2L_i},
\tag{8.27}
$$

$m$ 常取2或3，$R$ 是层外为反射壁时的目标往返反射系数，$L_i$ 为层厚。$\sigma_i=0$ 时 PML 方程必须退化为内部方程。显式推进（如二阶 SSP Runge–Kutta）时，时间步还受 $\sigma_{\max}$ 限制。

| 项目 | 特征吸收边界 | Tam 条件 | PML |
|---|---|---|---|
| 额外网格和变量 | 无 | 无 | 需要吸收层和辅助变量 |
| 斜入射与复杂波场 | 反射较明显 | 依赖远场、均匀流假设 | 较宽容，仍有离散反射 |
| 实现成本 | 低 | 中 | 高 |

无论用哪种，都应把监测点波形与更大计算域的参考解比较。“没有发散”不能证明没有反射。

### 8.3.6 选读：动量形式的声学 SIMPLE 算法

除了求解二阶波动方程，也可以直接以 $(\mathbf f,p')$ 为未知量，仿照流场 SIMPLE 求解式(8.18)和式(8.19)。**本项目代码没有采用这一路线**，这里只给出框架。

控制体积分后的连续性方程为

$$
\frac{V_P}{c_P^2}\frac{\partial p'_P}{\partial t}+\sum_{f}\mathbf f_f\cdot\mathbf A_f
=-\frac{V_P}{c_P^2}\frac{\partial P_P}{\partial t},
\tag{8.28}
$$

时间导数常用 BDF2，$(3\phi^{n+1}-4\phi^{n}+\phi^{n-1})/(2\Delta t)$。先用当前声压 $p'^*$ 解动量预测方程

$$
A_P\mathbf f_P^*=\sum_{NB}A_{NB}\mathbf f_{NB}^*-V_P\nabla p'^*_P+\mathbf S_P ,
\tag{8.29}
$$

同位网格上界面通量用 Rhie–Chow 插值以避免棋盘振荡，

$$
\mathbf f_f^*=\overline{\mathbf f^*}_f+D_f\Bigl[\overline{\nabla p'^*}_f-(\nabla p'^*)_f\Bigr],
\qquad D_f=\overline{\left(V/A_P\right)}_f ,
\tag{8.30}
$$

方括号中第二项由界面两侧单元中心声压直接差分得到。令 $p'=p'^*+p^c$，$\mathbf f=\mathbf f^*+\mathbf f^c$，略去邻点修正得 $\mathbf f^c_P=-(V_P/A_P)\nabla p^c_P$，代入连续性方程得到声压修正方程

$$
\frac{V_P}{c_P^2}\frac{\partial p^c_P}{\partial t}
-\sum_fD_f(\nabla p^c)_f\cdot\mathbf A_f
=-\sum_f\mathbf f_f^*\cdot\mathbf A_f
-\frac{V_P}{c_P^2}\frac{\partial(P_P+p'^*_P)}{\partial t}.
\tag{8.31}
$$

修正 $p'$、$\mathbf f$ 后由式(8.17)更新 $\rho'$，再由式(8.15)恢复 $\mathbf u'=(\mathbf f-\rho'\mathbf U)/(\rho_0+\rho')$，迭代到本时间步收敛。长距离传播时要特别注意对流格式和限制器带来的数值耗散。

## 8.4 固—声耦合

结构振动推动空气（或水）发声，声压又反过来压结构。两个子域在界面上双向作用，但振幅很小，网格固定不动，方程是线性的。

### 8.4.1 控制方程

静止、均匀、无黏介质中的小扰动满足

$$
\frac{\partial\rho'}{\partial t}+\rho_0\nabla\cdot\mathbf u'=q_m,
\qquad
\rho_0\frac{\partial\mathbf u'}{\partial t}=-\nabla p',
\tag{8.32}
$$

$q_m$ 为单位体积的质量注入率。利用 $p'=c_0^2\rho'$ 消去速度：

$$
\frac1{c_0^2}\frac{\partial^2p'}{\partial t^2}-\nabla^2p'=q_a,
\qquad q_a=\frac{\partial q_m}{\partial t}.
\tag{8.33}
$$

密度和声速随空间变化时应保留守恒形式 $\nabla\cdot(\rho_0^{-1}\nabla p')$。结构方程沿用第4章：

$$
\mathbf M_s\ddot{\mathbf d}+\mathbf C_s\dot{\mathbf d}+\mathbf K_s\mathbf d=\mathbf F_s .
\tag{8.34}
$$

### 8.4.2 两个界面条件

界面上有两套法向和两个方向的数据（图8.6）。

![固—声界面上的法向与交换量](figures/chap8/fig8-06-vibroacoustic-interface.svg)

**图8.6** 固—声界面的符号约定。

**力平衡（声 → 结构）：** 声压压在结构表面上，

$$
\boldsymbol\sigma_s\mathbf n_s=-p'\mathbf n_s .
\tag{8.35}
$$

**运动连续（结构 → 声）：** 界面上 $\mathbf u'\cdot\mathbf n_s=\dot{\mathbf d}\cdot\mathbf n_s$。对时间求导并代入式(8.32)的动量方程：

$$
\frac{\partial p'}{\partial n_s}=-\rho_0\,\ddot{\mathbf d}\cdot\mathbf n_s
\quad\Longleftrightarrow\quad
\frac{\partial p'}{\partial n_a}=+\rho_0\,\ddot{\mathbf d}\cdot\mathbf n_s .
\tag{8.36}
$$

理想声学介质只约束**法向**运动，不对结构施加切向条件。两个条件必须**同时**施加：只给结构加声压而不给声场加加速度，就退化成单向耦合。

若结构还受背景压力 $P$，载荷应含 $P+p'$；如果 $P$ 造成的预应力状态已单独计算，振动方程中只保留扰动部分，并考虑预应力对刚度的影响。

### 8.4.3 离散形式与附加质量

以 $\mathbf N_s$、$\mathbf N_a$ 表示结构与声学的界面形函数，定义耦合矩阵

$$
\mathbf G=\int_\Gamma\mathbf N_s^{\mathrm T}\,\mathbf n_s\,\mathbf N_a\,\mathrm d\Gamma .
\tag{8.37}
$$

结构受到的声学节点力是 $-\mathbf G\mathbf p$；由式(8.36)，声学方程的边界项是 $+\rho_0\mathbf G^{\mathrm T}\ddot{\mathbf d}$。于是

$$
\begin{aligned}
\mathbf M_s\ddot{\mathbf d}+\mathbf C_s\dot{\mathbf d}+\mathbf K_s\mathbf d+\mathbf G\mathbf p&=\mathbf F_s,\\
\mathbf M_a\ddot{\mathbf p}+\mathbf C_a\dot{\mathbf p}+\mathbf K_a\mathbf p-\rho_0\mathbf G^{\mathrm T}\ddot{\mathbf d}&=\mathbf Q_a,
\end{aligned}
\tag{8.38}
$$

其中 $\mathbf M_a=\int\mathbf N_a^{\mathrm T}\mathbf N_a/c_0^2$，$\mathbf K_a=\int\nabla\mathbf N_a^{\mathrm T}\cdot\nabla\mathbf N_a$。两个耦合块互为转置（差一个因子），这就是离散层面的作用—反作用与功的互易。若按第5章的习惯把声学方程整体除以 $\rho_0$，耦合项变为 $-\mathbf G^{\mathrm T}\ddot{\mathbf d}$，代码正是直接把法向加速度作为边界通量注入。不同文献把 $\rho_0$、负号放在不同位置，实现时应从自己的界面公式推导。

**频域。** 令各量正比于 $e^{\mathrm i\omega t}$：

$$
\begin{bmatrix}
\mathbf K_s+\mathrm i\omega\mathbf C_s-\omega^2\mathbf M_s & \mathbf G\\
\omega^2\rho_0\mathbf G^{\mathrm T} & \mathbf K_a+\mathrm i\omega\mathbf C_a-\omega^2\mathbf M_a
\end{bmatrix}
\begin{bmatrix}\hat{\mathbf d}\\\hat{\mathbf p}\end{bmatrix}
=\begin{bmatrix}\hat{\mathbf F}_s\\\hat{\mathbf Q}_a\end{bmatrix}.
\tag{8.39}
$$

该系统非对称，可能病态，需要变量缩放和合适的预条件。

**附加质量从哪里来。** 在不可压极限（$\mathbf M_a\to\mathbf 0$，$\mathbf C_a=\mathbf 0$）下，且声腔有压力释放边界使 $\mathbf K_a$ 可逆时，由第二式得 $\mathbf p=\rho_0\mathbf K_a^{-1}\mathbf G^{\mathrm T}\ddot{\mathbf d}$，代回第一式，质量矩阵多出一项

$$
\mathbf M_{\mathrm{add}}=\rho_0\,\mathbf G\mathbf K_a^{-1}\mathbf G^{\mathrm T},
\tag{8.40}
$$

它对称半正定，使结构固有频率降低。这就是式(8.4)中 $m_a$ 的离散对应物。可压缩时情况更丰富：见 8.4.6 节。

### 8.4.4 耦合算法

`coupling_type = structure_acoustic` 采用结构与声学都用隐式 Newmark（第5.3.2节）的分区紧耦合。按 8.2.2 节的六步展开：

```text
对每个时间步 n → n+1：
    保存结构 (d, v, a) 与声学 (p, p_t, p_tt, 质点速度)
    p_Γ ← 上一步的界面声压；重置 Aitken
    对 k = 1, 2, …：
        两个求解器回滚到 t_n
        结构载荷 = 声学面上的 p_Γ·n_a（= -p_Γ·n_s），守恒映射到结构节点
        结构 Newmark 推进一步 → 界面节点加速度
        插值到声学面心，取声学内法向分量 a_in = -a·n_a
        a_in 作为振动壁面通量，声学 Newmark 推进一步 → 新的界面声压 p~
        r = p~ - p_Γ；Aitken 更新 p_Γ
        若 k ≥ 2 且 ‖r‖/‖p~‖ < coupling_tolerance：退出
    记录能量和界面功
```

每次内迭代两个子域都要从 $t_n$ 重新推进。由于问题线性且附加质量比通常不大，实测每步只需 3—5 次迭代（见8.7.3节）。

### 8.4.5 显式中心差分方案

波传播问题常用显式格式，此时可不做内迭代。结构用交错中心差分：

$$
\begin{aligned}
\mathbf a^n&=\mathbf M_s^{-1}\bigl(\mathbf F_s^n-\mathbf G\mathbf p^n-\mathbf C_s\mathbf v^{n-1/2}-\mathbf K_s\mathbf d^n\bigr),\\
\mathbf v^{n+1/2}&=\mathbf v^{n-1/2}+\Delta t\,\mathbf a^n,\qquad
\mathbf d^{n+1}=\mathbf d^n+\Delta t\,\mathbf v^{n+1/2},
\end{aligned}
\tag{8.41}
$$

无阻尼声学方程随后使用刚算出的 $\mathbf a^n$：

$$
\mathbf p^{n+1}=2\mathbf p^n-\mathbf p^{n-1}
+\Delta t^2\,\mathbf M_a^{-1}\bigl(\mathbf Q_a^n-\mathbf K_a\mathbf p^n+\rho_0\mathbf G^{\mathrm T}\mathbf a^n\bigr).
\tag{8.42}
$$

两个子域都受 CFL 条件限制，$Co=c\,\Delta t/h_{\mathrm{eff}}\le Co_{\max}$，其中 $c$ 分别取声速和结构纵波速度；$Co_{\max}$ 与单元类型、集中质量和耦合强度有关（第5.6节），应留安全裕量。稳定不等于精确：线性单元通常每个波长至少需要约10个节点。

### 8.4.6 可作精确基准的一维问题

长 $L_s$ 的弹性柱（左端固定，纵波速 $c_s=\sqrt{(\lambda+2\mu)/\rho_s}$，阻抗 $Z_s=\rho_sc_s$）右端接长 $L_a$ 的声腔（声速 $c_a$，阻抗 $Z_a=\rho_ac_a$，末端刚壁）。设柱内 $u\propto\sin(\omega x/c_s)$，腔内 $p'\propto\cos[\omega(L_s+L_a-x)/c_a]$，在界面上同时满足式(8.35)与速度连续，得到耦合固有频率方程

$$
Z_s\cot\!\left(\frac{\omega L_s}{c_s}\right)+Z_a\cot\!\left(\frac{\omega L_a}{c_a}\right)=0 .
\tag{8.43}
$$

若声腔末端为压力释放（$p'=0$），第二项改为 $-Z_a\tan(\omega L_a/c_a)$。

由此可看出声腔对结构的作用随频率而变：

- $\omega L_a/c_a<\pi/2$：声腔像**弹簧**，使结构频率升高；低频极限下单位面积刚度为 $\rho_ac_a^2/L_a$。
- $\pi/2<\omega L_a/c_a<\pi$：声腔像**质量**，使结构频率降低。

当结构与声腔的固有频率接近且阻抗可比时，两个模态强烈耦合、频率相互排斥。因此耦合频率不能只由结构真空模态或声腔刚壁模态单独判断。

## 8.5 流—固耦合与 ALE 动网格

这是三种耦合中最复杂的一种：除了双向交换力和运动，结构变形还改变了流体区域的形状，流体网格必须跟着动。

### 8.5.1 界面条件

![流—固界面交换量与网格面扫过面积](figures/chap8/fig8-07-fsi-interface-and-gcl.svg)

**图8.7** (a) 流—固界面上交换的量；(b) 几何守恒律中使用的扫过面积。

无滑移界面要求运动连续和力平衡：

$$
\mathbf x_g=\mathbf x_{g,0}+\mathbf d,
\qquad
\mathbf u_f=\dot{\mathbf d}
\qquad(\text{在 }\Gamma\text{ 上}),
\tag{8.44}
$$

$$
\boldsymbol\sigma_s\mathbf n_s=\boldsymbol\sigma_f\mathbf n_s,
\qquad
\boldsymbol\sigma_f=-P\mathbf I+\boldsymbol\tau,
\tag{8.45}
$$

$\mathbf x_g$ 为界面网格点位置。无黏或滑移壁面只约束法向运动。结构载荷必须取总应力，不能只取压力而丢掉黏性力。

### 8.5.2 ALE 形式的流体方程

网格节点以速度 $\mathbf u_g$ 运动时，任意 Lagrange–Euler（ALE）描述的积分方程为

$$
\frac{\mathrm d}{\mathrm dt}\int_{V(t)}\rho\,\mathrm dV
+\oint_{\partial V(t)}\rho(\mathbf u-\mathbf u_g)\cdot\mathbf n\,\mathrm dS=0,
\tag{8.46}
$$

$$
\frac{\mathrm d}{\mathrm dt}\int_{V(t)}\rho\mathbf u\,\mathrm dV
+\oint_{\partial V(t)}\rho\mathbf u(\mathbf u-\mathbf u_g)\cdot\mathbf n\,\mathrm dS
=\oint_{\partial V(t)}\boldsymbol\sigma_f\mathbf n\,\mathrm dS+\int_{V(t)}\rho\mathbf b\,\mathrm dV .
\tag{8.47}
$$

与固定网格相比只有两处改动：对流通量用**相对速度** $\mathbf u-\mathbf u_g$，时间项保留随时间变化的控制体体积 $V_P^{n+1}$、$V_P^{n}$。物理速度边界条件不变。

### 8.5.3 几何守恒律

均匀来流在任意网格运动下都应保持不变。把 $\rho$、$\mathbf u$ 为常数代入式(8.46)可知，离散时必须满足几何守恒律（GCL）：

$$
\frac{V_P^{n+1}-V_P^{n}}{\Delta t}
=\sum_{f\in\mathcal F_P}\frac{\delta V_f^{n+1}}{\Delta t},
\tag{8.48}
$$

$\delta V_f^{n+1}$ 是面 $f$ 在这一步内扫过的体积（向单元外扫出为正）。二维中面是一条线段，端点从 $(\mathbf x_0^n,\mathbf x_1^n)$ 移到 $(\mathbf x_0^{n+1},\mathbf x_1^{n+1})$，扫过面积等于四边形两条对角线叉积的一半（图8.7b）：

$$
\delta V_f^{n+1}
=\tfrac12\,(\mathbf x_1^{n+1}-\mathbf x_0^{n})\times(\mathbf x_1^{n}-\mathbf x_0^{n+1}).
\tag{8.49}
$$

网格面通量必须由**扫过体积**得到，而不是用某一时刻的网格速度乘面积。时间格式也要配套：后向 Euler 用 $\delta V^{n+1}/\Delta t$；BDF2 的时间项是 $(3V^{n+1}-4V^{n}+V^{n-1})/(2\Delta t)$，相应的网格通量为

$$
\dot V_f=\frac{3\,\delta V_f^{n+1}-\delta V_f^{n}}{2\Delta t}.
\tag{8.50}
$$

违反 GCL 时，即使位移很小也会产生虚假质量源和压力振荡。自由流保持试验是动网格程序的必做检查。

### 8.5.4 网格运动

界面节点跟随结构，内部节点需要光顺地分摊变形。代码（`smoothMeshNodes`）对节点位移做加权拉普拉斯光顺：

$$
\Delta\mathbf x_n=\frac{\sum_m w_{nm}\,\Delta\mathbf x_m}{\sum_m w_{nm}},
\qquad
w_{nm}=\frac1{\ell_{nm}^2},
\tag{8.51}
$$

$m$ 遍历相邻节点，$\ell_{nm}$ 是参考网格上的边长（小单元更“硬”，有利于保住近壁网格）。用超松弛迭代求解，每次都从**参考网格**出发，避免变形累积。边界可设为固定、沿 $x$ 或 $y$ 滑移、或由结构给定。

| 方法 | 基本处理 | 优点 | 主要限制 |
|---|---|---|---|
| 弹簧类比 | 网格边当作弹簧，解节点平衡 | 简单、快 | 大变形易畸变 |
| 扩散/拉普拉斯光顺 | 解位移的扩散方程 | 稳健，权重可控 | 极大变形仍会失败 |
| 网格重构 | 删去畸变单元重新生成 | 适应大变形 | 成本高，插值误差 |
| 层铺法 | 增删边界层网格层 | 活塞类运动高效 | 运动形式受限 |
| 浸没边界 | 背景网格固定，用力或切割单元表示结构 | 适合大位移 | 近壁精度与守恒难保证 |
| 重叠网格 | 多套网格相对运动并插值 | 适合多体运动 | 挖洞、插值与守恒复杂 |

每次更新后都要检查负体积、扭曲和 GCL，不能只看界面位置对不对。

### 8.5.5 耦合算法

`coupling_type = flow_structure`，瞬态（`transient = true`）时每个时间步按 8.2.2 节展开为：

```text
保存流场（含网格、体积、扫过体积）与结构状态
d_Γ、u_Γ ← 上一步的收敛值；重置 Aitken
对 k = 1, 2, …：
    两个求解器回滚到 t_n                                   （k ≥ 2）
    按 d_Γ 光顺流体网格 → 扫过体积 → 网格通量
    把 u_Γ 设为流固壁面速度
    流场推进一步（内部做若干 SIMPLE 迭代）
    计算壁面面力 (P I - τ)·n_f，守恒映射为结构节点力
    结构 Newmark 推进一步
    结构界面位移插值到流体节点得 d~，r = d~ - d_Γ
    Aitken 更新 d_Γ；u_Γ 用同一个 ω 松弛
    若 k ≥ 2 且 ‖r‖/‖d~‖ < coupling_tolerance：退出
确认流场时间步
```

定常模式（`transient = false`）是同一个循环，只是两个子域都解定常方程、不需要回滚，网格从第2次迭代起移动，结束后让网格与收敛的位移对齐。

主要配置项：`flow_interface_patch`、`structure_interface_patch`、`flow_fixed_patches`、`flow_slide_x_patches`、`flow_slide_y_patches`、`ale_mesh_motion`、`max_coupling_iterations`、`coupling_tolerance`、`coupling_relaxation`、`flow_sub_iterations`。

若同时做流声分解，结构载荷中的压力应是 $P+p'$；如果流场求解器给出的压力已经包含 $p'$（可压缩求解），不能再叠加一次。

## 8.6 多场联合与工程实现

### 8.6.1 三场同时存在时的时间步

现有代码的每个 `coupling_type` 只处理一对（或流—热—固）耦合，**没有**现成的流—固—声三场模式。需要三场时，可按耦合强弱组合前面的算法：强耦合对放在内层迭代，单向路径放在收敛之后。

```text
进入时间步 [t_n, t_(n+1)]
    ┌ 内层迭代（流—固强耦合，8.5.5节）
    │    动网格与 GCL → 流场 (U, P) → 面力 → 结构 (d) → 松弛
    └ 直到界面位移收敛
    流 → 声：传递背景场与声源（8.3节）
    声场推进，壁面加速度取结构收敛值（8.4节）
    若声压对结构的反作用不可忽略（重介质、近共振）：
        把声学推进和 p' 载荷一并放进内层迭代
确认时间层
```

加载到结构上的力为

$$
\mathbf F_{\Gamma}=\int_\Gamma\bigl[-(P+p')\,\mathbf n_s+\boldsymbol\tau\,\mathbf n_s\bigr]\,\mathrm d\Gamma .
\tag{8.52}
$$

### 8.6.2 多速率时间推进

声学和结构往往需要不同的时间步。设同步步长与子步满足

$$
\Delta t_{\mathrm{sync}}=m\,\Delta t_{\mathrm{sub}},
\qquad m\in\mathbb N,
\tag{8.53}
$$

步长小的子域走 $m$ 步，步长大的走一步；子步所需的对方数据用时间基函数插值，$\phi(t)\approx\sum_\ell\phi_\ell L_\ell(t)$。应遵守：

- 每个子域各自满足稳定性和精度要求；
- 所有子域在同步时刻对齐，不使用对方尚未算出的值，谨慎使用高阶外推；
- 力和加速度的时间平均方式要保持界面功一致；
- 结果应与统一小步长的结果做对比。

本课程代码目前各子域使用同一步长。

### 8.6.3 代码结构与算例配置

```text
CoupledSolver  (physics = coupled)
  │  读取 coupling_type 和各子域算例文件；组织时间步与内迭代
  ├─ 子域求解器：SimpleSolver / SolidHeatSolver / ElasticSolver /
  │             AcousticSolver / NeutronSolver
  ├─ InterfaceMapper ：重叠段载荷映射、节点与面心插值、体积映射、网格光顺
  └─ AitkenRelaxation：界面变量的动态松弛
```

| `coupling_type`（别名） | 内容 | 章节 |
|---|---|---|
| `flow_acoustic`（`aeroacoustic`） | 流—声 | 8.3 |
| `structure_acoustic`（`vibroacoustic`） | 固—声 | 8.4 |
| `flow_structure`（`fsi`） | 流—固 | 8.5 |
| `ale_gcl`（`gcl`） | 动网格自由流保持检验 | 8.5 |
| `flow_heat`（`cht`）、`flow_heat_structure`（`ftsi`） | 共轭传热、流—热—固 | 第7章 |
| `neutron_flow_heat_msr`（`msr`）、`neutron_flow_heat_pwr`（`pwr`） | 核—热—流 | 第9章 |

每个子域仍是能独立运行的求解器，耦合层只通过少量接口与它交互：读取面力或场量、设置边界运动/载荷/背景场、保存与回滚状态。

## 8.7 验证算例与结果分析

### 8.7.1 分层验证

耦合计算应自下而上验证，不能直接拿最终云图说话：

1. **单物理场**：流场、结构、声场各自对解析解或基准解（第3—5章）。
2. **网格运动**：自由流保持（GCL）。
3. **界面传递**：总力、总力矩、虚功。
4. **两场耦合**：有解析解或参考解的简单构型（对流平面波、柱—腔、受压弹性壁）。
5. **复杂构型与完整系统**：网格与时间步收敛，并与整体耦合或高保真结果比较。

下面三组算例由以下命令生成：

```bash
make validate-coupling
```

```bash
make validate-coupling-complex
```

阅读结果时要区分两类结论：**有解析解可比**的给出误差；**没有参考解**的只能说明现象合理、守恒性和收敛性达标。

### 8.7.2 流—声算例

**算例设置**

1. `uniform_convected_wave`：`SimpleSolver` 在 $40\times8$ 四边形网格上解均匀流 $\mathbf U_0=(0.3,0)$，传递到独立的 $80\times16$ **四边形/三角形混合**声学网格（$x<1$ 为四边形，$x>1$ 为三角形）。平面波传播一个周期 $T=1/1.3$ s，对比 $p'=\sin(2\pi x-2\pi\cdot1.3t)$。
2. `poiseuille_shear_refraction`：$40\times16$ 网格上的层流 Poiseuille 流（平均 $0.25$、中心 $0.375$ m/s），映射到 $80\times20$ 声学管道；$t=0$ 在 $(1.0,0.5)$ 释放高斯脉冲，推进到 $t=1.5$ s。
3. `complex_aeroacoustic_thermal_refraction`：$[0,4]\times[0,1]$ 内下壁 $600$ K、上壁 $300$ K 的分层温度场，传给 $64\times20$ 声学网格，$c(T)=\sqrt{\gamma RT}$（取缩放气体常数使 $c(300\,\mathrm K)=1$，$c(600\,\mathrm K)=\sqrt2$）；脉冲位于 $(0.8,0.5)$，左右端吸收、上下刚壁，Newmark $\Delta t=0.01$ s 至 $t=1.8$ s。
4. `complex_acoustic_oblique_absorbing`（纯声学算例，背景流直接给定）：$[0,4]^2$，$60\times60$ 网格，$\mathbf M=(0.2,0.15)$，中心 $1$ Hz 单极子，四周为第5.4.3节的对流吸收边界。

**结果**

| 算例 | 指标 | 数值结果 | 参考 | 性质 |
|---|---|---|---|---|
| `uniform_convected_wave` | 中心线相对 $L_2$ 误差 | `1.044%` | 解析行波 | 定量验证 |
| `poiseuille_shear_refraction` | 中心线与壁面声压峰值位置的平均 | $2.75$ m（中心 $2.70$，壁面 $2.80$） | 静止介质 $2.50$ m；均匀平均流估计 $2.875$ m | 半定量 |
| 同上 | 壁面峰值 / 中心线峰值 | `1.874` | 无 | 定性 |
| `complex_aeroacoustic_thermal_refraction` | 冷壁 / 热壁最大声压 | `2.48` | 无 | 定性 |
| `complex_acoustic_oblique_absorbing` | 下游/上游波长比 | `1.685`（$\lambda_{\mathrm{dn}}=1.239$，$\lambda_{\mathrm{up}}=0.736$） | $1.25/0.75=1.667$ | 定量验证，误差 `1.10%` |

**分析**

- 均匀流算例中，波前穿过 $x=1$ 处的四边形—三角形过渡面后保持平直，说明背景场的体积映射和对流算子在混合网格上工作正常。
- 剪切流中，顺流传播的波在中心区走得快、近壁区走得慢，声线向壁面弯折，使壁面声压高于中心（图8.8、图8.9）。这是 Pridmore–Brown 剪切折射的典型特征；本算例没有与其理论解作定量比较。
- 热分层中，下壁热区声速高，波传播快；声能向声速低的上壁偏折并在那里增强（图8.10a）。脚本还记录了两壁最大声压所在位置（下壁 $3.94$ m，上壁 $2.62$ m），但二者未必属于同一个波峰，不能当作波前位置与声速比直接比较。
- 斜向流算例中，波长在上游压缩、下游拉长，与 $1\mp|\mathbf M|$ 一致，四条边界和角点无明显回波（图8.10b）。

![Poiseuille 剪切流背景与折射后的声压场](../validation/figures/coupling_flow_acoustic_shear_contour.svg)

**图8.8** `poiseuille_shear_refraction`：映射来的抛物线速度场（上）与 $t=1.5$ s 的声压场（下）。

![剪切流中横截面声压分布](../validation/figures/coupling_flow_acoustic_transverse.svg)

**图8.9** 同一算例在壁面峰值截面 $x=2.80$ m 上的横向声压分布。

![热分层声折射与斜向平均流吸收边界](figures/chap8/res8-thermal-refraction-absorbing.svg)

**图8.10** (a) `complex_aeroacoustic_thermal_refraction`；(b) `complex_acoustic_oblique_absorbing`。

### 8.7.3 固—声算例

**算例设置**

1. `coupled_bar_cavity_vibroacoustics`：弹性柱 $[0,1]\times[0,0.5]$（$E=75$，$\nu=0.25$，$\rho_s=10$，故 $c_s=3$、$Z_s=30$），左端固定，以一阶纵振模态 $u_x=10^{-3}\sin(\pi x/2)$ 释放（真空基频 $\omega_{\mathrm{vac}}=4.7124$ rad/s）；右端接声腔 $[1,2]\times[0,0.5]$（$\rho_a=1$，$c_a=2$，$Z_a=2$，其余壁面刚性）。Newmark（$\beta=0.25$，$\gamma=0.5$）$\Delta t=0.005$ s 共800步。式(8.43)即 $30\cot(\omega/3)+2\cot(\omega/2)=0$，基频根 $\omega=4.5437$ rad/s。
2. `complex_vibro_2d_plate_cavity`：两端固支薄板 $[0,1]\times[-0.08,0]$（$20\times2$ 网格，$E=5400$，$\nu=0.3$，$\rho_s=10$）与刚壁声腔 $[0,1]^2$（$25\times25$ 网格，$c_a=4$）在底面耦合，两侧界面网格**不匹配**。初始激发声腔 $(0,1)$ 驻波模态（幅值 $1.0$），其频率与薄板一阶弯曲频率接近。

**结果**

| 算例 | 动力学指标 | 参考 | 能量与收敛 |
|---|---|---|---|
| `coupled_bar_cavity_vibroacoustics` | 耦合基频 `4.5713 rad/s`；声腔最多获得 `42.8%` 初始能量 | `4.5437 rad/s`（相差 `0.606%`） | $E_s+W_{a\leftarrow s}$ 漂移 `7.22e-5`；$E_s+E_a$ 漂移 `1.27e-2`；每步约3次迭代 |
| `complex_vibro_2d_plate_cavity` | 强拍频，最多 `89.2%` 的初始声能转为薄板机械能 | 无阻尼闭合系统 $E_s+E_a$ 应为常数 | $E_s+E_a$ 漂移 `6.99e-5`；每步约5次迭代 |

**分析**

- 柱—腔算例中 $\omega L_a/c_a\approx2.3$，落在 $(\pi/2,\pi)$ 内，声腔表现为附加质量，频率由 $4.7124$ 降到精确值 $4.5437$ rad/s，与 8.4.6 节的判断一致（图8.12）。界面处 $\sigma_{xx}=-p'$（图8.11）。
- 能量在两个子域间往返（图8.13）。$E_s+W$ 只用界面功记账，检验的是耦合迭代与结构积分；$E_s+E_a$ 中的 $E_a$ 由质点速度时间积分得到，还包含声学侧的离散误差，因此漂移较大（约1.3%）。
- 二维板—腔算例中能量交换接近90%，总能量漂移仍只有 $0.007\%$（图8.14），说明紧耦合迭代没有引入明显的虚假能量。

![弹性柱与声腔的联合场分布](../validation/figures/coupling_vibro_contour.svg)

**图8.11** `coupled_bar_cavity_vibroacoustics` 在 $t=4.0$ s 的位移/应力与声压。

![耦合频散函数与数值基频](figures/chap8/res8-vibro-dispersion.svg)

**图8.12** 式(8.43)左端函数 $D(\omega)$ 与数值测得的耦合基频。

![柱—腔系统的能量交换](figures/chap8/res8-vibro-energy.svg)

**图8.13** 结构机械能、声能与累计界面功的时程。

![二维固支板与声腔的强耦合](../validation/figures/coupling_complex_vibro_plate.svg)

**图8.14** `complex_vibro_2d_plate_cavity`：非匹配界面的场分布与能量时程。

### 8.7.4 流—固算例

**算例设置**

1. `complex_ale_gcl_freestream`：单位方形、$16\times16$ 网格，均匀来流 $(1.5,0.5)$ m/s；外边界不动，内部节点按 $1$ Hz、幅值 $0.08$ m 周期畸变（最大节点位移 $0.113$ m，单元体积变化超过30%），分别用后向 Euler 和 BDF2。
2. `ale_channel_fsi`：流体 $[0,4]\times[0.2,1.0]$（$32\times12$，平均速度 $1.0$，$\mu=0.05$）与弹性壁 $[0,4]\times[0,0.2]$（$24\times6$，$E=50$，$\nu=0.3$，底面固支、两端 `rollerX`）；定常双向耦合。一维受限压缩参考解 $u_y=-p(x)h_s/M_s$，$M_s=E(1-\nu)/[(1+\nu)(1-2\nu)]=67.308$ Pa。
3. `complex_fsi_cavity_transient_ale`：顶盖驱动方腔（$20\times20$，$\mu=0.05$，顶盖速度 $1.0$）配两端固支弹性底板（$16\times3$，$E=250$，$\rho_s=10$，Rayleigh 阻尼 $\alpha_M=0.5$、$\beta_K=0.005$），$\Delta t=0.05$ s 推进30步。方腔四壁都给定速度、没有固定压力边界，流体面积必须守恒，压力水平 $p_0$ 由结构求解中的体积约束确定（第7章 §7.8.3）。
4. `complex_fsi_baffle_bending`：通道 $[0,4]\times[0,1]$（抛物线入口，平均 $0.6$，$\mu=0.02$，$Re=30$）中底部固支的悬臂折板 $[1.45,1.55]\times[0,0.5]$（$3\times15$，$E=2000$，$\nu=0.3$）。迎流面、顶面和背流面合为一个耦合界面，上下壁网格允许沿 $x$ 滑移。

**结果**

| 算例 | 数值结果 | 对照 | 守恒与收敛 |
|---|---|---|---|
| `complex_ale_gcl_freestream` | 速度误差：后向 Euler `2.26e-14`，BDF2 `3.62e-14`；$\max\lvert\Delta p\rvert=1.13\times10^{-13}$ | 精确解为均匀流 | 质量不平衡 `5.55e-17` |
| `ale_channel_fsi` | 最大位移 `11.06 mm`；压降 `3.587 Pa` | 刚性壁 `3.593 Pa`；一维压缩解 | 总力误差 `0.00`；7次迭代 |
| `complex_fsi_cavity_transient_ale` | 底板最大位移：30步中峰值 `0.415 mm`（末步 `0.210 mm`）；末步 $p_0=-0.0199$ Pa | 无参考解；流体面积应恒定 | 面积误差 $<10^{-14}$；总力误差 `8.5e-15`；平均每步 `5.8` 次迭代 |
| `complex_fsi_baffle_bending` | 阻力 $F_x=0.964$ N；端部挠度 `76.41 mm`；背流区 $U_{x,\min}=-0.181$ m/s | 梁估算 `85.99 mm`（相差约 `11%`） | 总力误差 `0.00`；网格无翻转 |

**分析**

- GCL 算例在大畸变下仍把均匀流保持到机器精度（图8.15），说明式(8.49)与时间格式匹配正确。后面三个算例以此为前提。
- 弹性通道中，入口高压把底壁压下，过流面积增大，驱动压降略有降低；网格变形经光顺平滑地衰减到固定顶壁（图8.16）。数值挠度与一维受限压缩解几乎重合，壁面剪应力引起的切向位移是一维模型没有的二维效应（图8.17）。
- 瞬态底腔算例考察“回滚 + 动网格 + 松弛”的整套瞬态流程：30步全部收敛（图8.18）。底板呈左凸右凹的 S 形，净面积为零；若不施加体积约束，耦合残差与总力检查照样通过，底板却整体下沉、流体面积凭空增大，因此封闭域算例必须单独检查面积（或单元质量不平衡）。它没有参考解；要确认精度应再做时间步和网格收敛（习题9）。
- 折板算例考察双面界面的映射：靠法向判据区分迎流面与背流面，不发生跨面误映射（图8.19）。梁估算假设合力沿高度均匀分布并忽略根部的二维效应，只用于量级对照；端部挠度约为板高的 $15\%$，已超出小变形假设的精度范围。

![动网格自由流保持检验](../validation/figures/coupling_complex_ale_gcl.svg)

**图8.15** 最大畸变时刻的网格与自由流误差时程。

![弹性通道的动网格与位移](../validation/figures/coupling_fsi_ale_grid.svg)

**图8.16** `ale_channel_fsi` 的变形网格（上，放大15倍）与垂直位移（下）。

![弹性壁挠度与一维解对比](../validation/figures/coupling_fsi_wall.svg)

**图8.17** 界面挠度沿程分布与一维受限压缩解。

![顶盖驱动弹性底腔](../validation/figures/coupling_complex_fsi_cavity.svg)

**图8.18** `complex_fsi_cavity_transient_ale`：$t=1.5$ s 的速度大小与底板变形（放大约96倍）、面积守恒的底板位移分布，以及最大位移与压力水平 $p_0$ 的时程。

![通道内悬臂折板的流固耦合](figures/chap8/res8-fsi-baffle.svg)

**图8.19** `complex_fsi_baffle_bending`。

## 8.8 后处理、能量与常见错误

### 8.8.1 声压级

$$
p_{\mathrm{rms}}=\sqrt{\frac1{T}\int_{t_1}^{t_1+T}p'^2\,\mathrm dt},
\qquad
\mathrm{SPL}=20\log_{10}\frac{p_{\mathrm{rms}}}{p_{\mathrm{ref}}},
\tag{8.54}
$$

空气声学取 $p_{\mathrm{ref}}=20\,\mu$Pa，水声学取 $1\,\mu$Pa。采样时间要覆盖足够多的周期；做频谱时应说明窗函数和频率分辨率。

### 8.8.2 能量检查

静止介质的线性声能为

$$
E_a=\frac12\int_{\Omega_a}\left(\frac{p'^2}{\rho_0c_0^2}+\rho_0\lvert\mathbf u'\rvert^2\right)\mathrm d\Omega .
\tag{8.55}
$$

结构机械能为动能加应变能。无外功、无阻尼的固—声系统中两者之和守恒；声场从结构得到的功率为

$$
\mathcal P_{a\leftarrow s}=\int_\Gamma p'\,\dot{\mathbf d}\cdot\mathbf n_s\,\mathrm d\Gamma,
\tag{8.56}
$$

结构得到 $-\mathcal P_{a\leftarrow s}$。松耦合或非共轭映射引起的问题，往往先表现为能量漂移，然后才看得出位移误差。吸收边界和 PML 带走的能量是物理出流，不算不守恒；流—热问题中热量与机械能要分开统计。

### 8.8.3 常见错误

| 类别 | 错误 | 正确做法 |
|---|---|---|
| 物理量 | 把 $P$ 当作声压，或重复加载总压力 | 区分 $P$ 与 $p'$ |
| 流—声 | $P$ 非定常时仍用 $p'=c_0^2\rho'$；一阶与二阶源项混用 | 见式(8.17)、(8.20) |
| 流—声 | 偶极子载荷未扣均值；两类声源重复施加 | 扣除时均力；只选一种源模型 |
| 声学数值 | 用一阶迎风长距离传播；把零梯度当无反射边界 | 做色散与反射测试 |
| 界面 | 只对压力插值，不查总力、力矩和功 | 用守恒映射并检查 |
| 固—声 | 只加声压载荷，漏掉加速度边界；法向符号反了 | 见式(8.35)、(8.36) |
| 动网格 | 网格速度不满足 GCL | 用扫过体积并做自由流试验 |
| 迭代 | 内迭代不回滚到 $t_n$ | 每次从同一时间层重算 |
| 迭代 | 发散时只减小时间步 | 检查附加质量，改用隐式分区和松弛 |
| 迭代 | 只看子域残差 | 检查界面残差 |
| 验证 | 只展示云图 | 网格、时间步收敛与守恒检查 |

## 本章小结

- 分区耦合就是求解界面方程 $\mathbf x=\mathcal H(\mathbf x)$：保存、预测、回滚求解、传递、松弛、接受。
- 附加质量比 $\mu>1$ 时不松弛的迭代必然发散；Aitken 松弛能自动估计合适的 $\omega$。
- 力按积分守恒传递，运动按插值传递；两者互为转置时界面功一致。
- 流—声是单向体积耦合，关键是分清 $P$ 与 $p'$ 并给对声源。
- 固—声是双向界面耦合，声压载荷与法向加速度缺一不可。
- 流—固还要移动网格，必须满足几何守恒律。

## 本章习题

1. 画出流—声—固三条耦合路径，说明哪些情况可以安全地只做单向耦合。
2. 从可压缩连续性方程推导式(8.18)和式(8.20)，说明为什么两者源项的时间导数阶数不同。
3. 对式(8.3)的模型，推导固定松弛的收敛范围，并验证 Aitken 两步内收敛。
4. 证明式(8.8)总力守恒；在什么条件下它与式(8.10)虚功共轭？给出一个不共轭的网格例子。
5. 由均匀流保持要求推导式(8.48)，并对一个平移的方形单元验证式(8.49)的符号。
6. 推导式(8.35)和式(8.36)，检查两侧法向符号。
7. 由式(8.38)推导附加质量矩阵(8.40)，并说明可压缩时声腔为什么也可能使结构频率升高。
8. 比较特征吸收边界、Tam 条件和 PML，并设计一个测量反射系数的试验。
9. 为 `complex_fsi_cavity_transient_ale` 设计时间步收敛研究，列出每个时间步必须保存和回滚的状态。
10. 解释柱—腔算例中 $E_s+W$ 与 $E_s+E_a$ 两种能量检查为什么给出不同量级的漂移。

## 延伸阅读

1. Patankar, S. V. *Numerical Heat Transfer and Fluid Flow*. Hemisphere, 1980.
2. Tam, C. K. W., and Webb, J. C. Dispersion-relation-preserving finite difference schemes for computational acoustics. *Journal of Computational Physics*, 1993, 107: 262–281.
3. Tam, C. K. W. Computational aeroacoustics: issues and methods. *AIAA Journal*, 1995, 33: 1788–1796.
4. Donea, J., Huerta, A., Ponthot, J.-Ph., and Rodríguez-Ferran, A. Arbitrary Lagrangian–Eulerian methods. In *Encyclopedia of Computational Mechanics*, Wiley, 2004.
5. Felippa, C. A., Park, K. C., and Farhat, C. Partitioned analysis of coupled mechanical systems. *Computer Methods in Applied Mechanics and Engineering*, 2001, 190: 3247–3270.
6. Badia, S., Nobile, F., and Vergara, C. Fluid–structure partitioned procedures based on Robin transmission conditions. *Journal of Computational Physics*, 2008, 227: 7027–7051.
