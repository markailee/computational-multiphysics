# 第3章 单场求解算法：SIMPLE 与基本流动计算

第2章讨论了单个通用输运方程的有限体积离散。对于实际流动，连续性方程、动量方程、能量方程以及湍流模型方程相互耦合，不能简单地把每个方程完全独立地求解。特别是不可压缩流动的压力没有独立的随时间演化的控制方程，它通过连续性约束影响速度场。因此，压力—速度耦合是流场求解的核心问题。

本章按由基础到复杂的顺序介绍压力基分离式求解方法。首先推导 SIMPLE 算法及压力修正方程，讨论交错网格、同位网格和动量插值；随后介绍 RANS、$k$–$\varepsilon$、$k$–$\omega$ 和 LES 湍流模拟；最后把能量方程、湍流传热、热膨胀及可压缩性纳入统一的迭代框架。

## 3.1 压力基求解方法：SIMPLE 算法流程及动量插值

### 3.1.1 联立求解与分离求解

离散后的流场方程可以采用两类基本求解方式。

- **联立式求解**：将全部或部分未知量的代数方程组成一个大型系统同时求解。变量之间的耦合较强，但矩阵规模大、结构复杂，求解成本和内存需求较高。
- **分离式求解**：按照一定顺序求解若干较小的问题，通过反复迭代实现变量耦合。每个子问题通常对应一个速度分量、压力或其他标量，便于复用第2章的稀疏求解器。

分离式求解又包括原始变量法和非原始变量法。涡量—流函数方法通过交叉求导消去压力，并引入流函数自动满足二维不可压缩连续性方程，但其三维推广和边界处理不够方便。原始变量法则直接求解速度和压力，其中 SIMPLE、SIMPLEC 和 PISO 等压力修正算法应用最广。

### 3.1.2 控制方程与压力—速度耦合

可压缩或变密度牛顿流体的连续性和动量方程可写为

$$
\frac{\partial\rho}{\partial t}
+\frac{\partial(\rho u_k)}{\partial x_k}=0,
\tag{5.1}
$$

$$
\frac{\partial(\rho u_i)}{\partial t}
+\frac{\partial(\rho u_k u_i)}{\partial x_k}
=-\frac{\partial p}{\partial x_i}
+\frac{\partial}{\partial x_k}
\left[\mu\left(\frac{\partial u_i}{\partial x_k}
+\frac{\partial u_k}{\partial x_i}\right)\right]
+\frac{\partial}{\partial x_i}
\left(\lambda\frac{\partial u_k}{\partial x_k}\right)
+\rho f_i .
\tag{5.2}
$$

对于不可压缩流动，$\rho$ 为常数且 $\nabla\cdot\mathbf U=0$。压力在动量方程中以梯度出现，而连续性方程只含速度。若给定一个不满足连续性约束的速度场，就需要调整压力，使压力梯度驱动出的速度修正消除质量不平衡。

### 3.1.3 压力棋盘振荡与网格布置

以一维、常系数动量方程为例，若在同一个节点集合上存储压力和速度，并用跨越一个节点的中心差分近似压力梯度，则

$$
\left(\frac{\mathrm dp}{\mathrm dx}\right)_i
\approx\frac{p_{i+1}-p_{i-1}}{2\delta x}.
\tag{5.3}
$$

该梯度不包含当前节点压力 $p_i$。在平滑压力场上叠加形如

$$
p_i=p_i^{\mathrm{smooth}}+(-1)^i\widehat p
\tag{5.4}
$$

的交替压力扰动，离散压力梯度可能完全不变。这样的压力振荡不能被常规动量方程识别，称为**棋盘压力振荡**。

解决这一问题的一种经典方法是采用**交错网格**：标量压力位于控制体中心，速度分量位于相应方向的控制体界面上。东侧界面速度 $u_e$ 两侧的压力正好是 $p_P$ 和 $p_E$，因此压力梯度由相邻的 $1$–$\delta$ 压差直接构造：

$$
-\int_{V_e}\frac{\partial p}{\partial x}\,\mathrm dV
\approx A_e(p_P-p_E).
\tag{5.5}
$$

交错网格能够自然地抑制棋盘振荡，并使连续性方程中的界面速度直接可用，但在曲线坐标和非结构化网格上实现较复杂。同位网格则把所有变量存储在单元中心，需要借助动量插值恢复界面压力—速度耦合。

### 3.1.4 动量方程的试探速度解

在交错网格上，东侧速度控制体的离散动量方程可写为

$$
a_e u_e=\sum_{NB}a_{NB}u_{NB}+b_e+A_e(p_P-p_E).
\tag{5.6}
$$

系数 $a_e$、$a_{NB}$ 和源项 $b_e$ 由当前迭代的速度、密度、黏度、时间步长以及对流—扩散格式决定。用当前压力估计 $p^*$ 求解动量方程，得到试探速度：

$$
a_e u_e^*=\sum_{NB}a_{NB}u_{NB}^*+b_e
+A_e(p_P^*-p_E^*).
\tag{5.7}
$$

一般情况下，$u_e^*$ 不满足离散连续性方程。定义修正量

$$
p=p^*+p',\qquad u_e=u_e^*+u_e'.
\tag{5.8}
$$

假设修正后的速度和压力仍满足同一层次的线性化动量方程，则

$$
a_e(u_e^*+u_e')
=\sum_{NB}a_{NB}(u_{NB}^*+u_{NB}')+b_e
+A_e(p_P^*+p_P'-p_E^*-p_E').
\tag{5.9}
$$

减去式（5.7），得到严格的速度修正关系

$$
a_eu_e'=\sum_{NB}a_{NB}u_{NB}'+A_e(p_P'-p_E').
\tag{5.10}
$$

若直接求解式（5.10），所有邻点速度修正将全场联立，失去了分离求解的优势。SIMPLE 的核心近似是**忽略邻点速度修正的影响**，从而得到

$$
u_e'=d_e(p_P'-p_E'),
\qquad d_e=\frac{A_e}{a_e}.
\tag{5.11}
$$

因此，改进速度为

$$
u_e=u_e^*+d_e(p_P'-p_E'),
\qquad
v_n=v_n^*+d_n(p_P'-p_N'),
\qquad d_n=\frac{A_n}{a_n}.
\tag{5.12}
$$

压力修正一旦求得，速度便可用局部代数关系更新。下一步是利用连续性方程构造 $p'$ 的方程。

## 3.2 压力修正方程与 SIMPLE 算法

### 3.2.1 压力修正方程的推导

对固定二维控制体积分连续性方程，并采用一阶隐式时间离散，可得

$$
\frac{\rho_P-\rho_P^n}{\Delta t}V_P
+(\rho u)_eA_e-(\rho u)_wA_w
+(\rho v)_nA_n-(\rho v)_sA_s=0.
\tag{5.13}
$$

将 $u=u^*+u'$、$v=v^*+v'$ 及式（5.12）代入。对于不可压缩流动，整理为标准的压力修正方程：

$$
a_Pp_P'=a_Ep_E'+a_Wp_W'+a_Np_N'+a_Sp_S'+b_P,
\tag{5.14}
$$

其中

$$
a_E=\rho_ed_eA_e,\quad
a_W=\rho_wd_wA_w,\quad
a_N=\rho_nd_nA_n,\quad
a_S=\rho_sd_sA_s,
\tag{5.15}
$$

$$
a_P=a_E+a_W+a_N+a_S,
\tag{5.16}
$$

$$
\begin{aligned}
b_P={}&-\frac{\rho_P-\rho_P^n}{\Delta t}V_P\\
&+(\rho u^*)_wA_w-(\rho u^*)_eA_e
+(\rho v^*)_sA_s-(\rho v^*)_nA_n .
\end{aligned}
\tag{5.17}
$$

右端 $b_P$ 是试探场的**负质量残差**。若试探速度已满足连续性方程，则 $b_P=0$。因此，压力修正方程的源项可直接用于构造质量守恒收敛指标。

式（5.14）在结构上与稳态扩散方程相似，但物理意义不同：它不是独立的物理压力输运方程，而是由动量修正关系和离散质量守恒共同导出的压力修正方程。

### 3.2.2 压力修正方程的边界条件

压力修正方程必须与流场边界条件一致。

**给定边界法向速度。** 边界速度已经确定，不需要修正，即 $u_b'=0$。在组装压力修正方程时，相当于令穿过该边界的压力修正扩散系数为零。这对应齐次 Neumann 型条件

$$
\frac{\partial p'}{\partial n}=0.
\tag{5.18}
$$

**给定压力。** 边界压力不再修正，因此

$$
p_b'=0.
\tag{5.19}
$$

这对应 Dirichlet 条件，也为压力场提供参考水平。

若整个流场边界都只给定速度，不可压缩压力仅由梯度决定，压力修正矩阵会具有常数零空间。此时需要在一个单元固定压力参考值，或采用等价的零均值约束。参考值不改变速度场，但会影响压力的绝对数值。

### 3.2.3 SIMPLE 算法流程

SIMPLE 是 *Semi-Implicit Method for Pressure-Linked Equations* 的缩写，即求解压力耦合方程的半隐方法。一个典型的稳态外迭代过程如下。

1. 给定压力 $p^*$ 和速度初场，计算物性、动量系数及松弛后的对角项。
2. 分别求解各方向动量方程，得到试探速度 $\mathbf U^*$。
3. 由 $\mathbf U^*$ 计算各单元质量残差，组装压力修正方程。
4. 求解 $p'$ 方程。
5. 修正速度，使其在当前修正关系下满足离散连续性方程。
6. 按 $p=p^*+\alpha_pp'$ 更新压力，其中 $\alpha_p$ 为压力亚松弛因子。
7. 求解与流场耦合的温度、湍流量或其他标量方程。
8. 更新系数和物性，检查质量、动量及其他方程残差；未收敛则返回步骤1。

下面将动量预测和压力更新中的松弛写成明确形式。记 $u_e^{\mathrm{old}}$ 为上一外迭代的速度，$0<\alpha_u\leq1$、$0<\alpha_p\leq1$ 分别为动量和压力亚松弛因子；因子等于 $1$ 时不施加松弛。

**动量方程的亚松弛。** 对式（5.7）施加亚松弛，实际求解的方程为

$$
\frac{a_e}{\alpha_u}u_e^*
=\sum_{NB}a_{NB}u_{NB}^*+b_e
+A_e(p_P^*-p_E^*)
+\frac{1-\alpha_u}{\alpha_u}a_eu_e^{\mathrm{old}}.
$$

整理后可看出其等价于

$$
u_e^*=u_e^{\mathrm{old}}+\alpha_u(\widetilde u_e-u_e^{\mathrm{old}}),
\qquad
\widetilde u_e=
\frac{\sum_{NB}a_{NB}u_{NB}^*+b_e+A_e(p_P^*-p_E^*)}{a_e}.
$$

因此，亚松弛只接受当前动量预测变化量的一部分。矩阵组装时通常不先求 $\widetilde u_e$，而是直接采用有效对角项和源项

$$
a_e^{\alpha}=\frac{a_e}{\alpha_u},
\qquad
b_e^{\alpha}=b_e+\frac{1-\alpha_u}{\alpha_u}a_eu_e^{\mathrm{old}}.
$$

等价地，在原矩阵对角项上增加 $a_e(1/\alpha_u-1)$，并在右端增加该增量与 $u_e^{\mathrm{old}}$ 的乘积。压力梯度系数 $A_e$ 不再乘以 $\alpha_u$。当外迭代收敛、$u_e^*=u_e^{\mathrm{old}}$ 时，附加项相互抵消，松弛方程恢复为原动量方程（5.7）。

松弛也改变了速度修正所用的有效动量对角项。由松弛后的动量方程重新推导式（5.10）—（5.12），可得

$$
d_e^{\alpha}=\frac{A_e}{a_e^{\alpha}}
=\alpha_u\frac{A_e}{a_e},
\qquad
u_e'=d_e^{\alpha}(p_P'-p_E').
$$

因此，式（5.15）的压力修正系数以及同位网格上的 $D_P^u$、$d_e$ 都应由**松弛后的动量对角项**构造。不能在动量矩阵中使用 $a_e/\alpha_u$，却在压力修正方程和 Rhie–Chow 插值中仍使用未松弛的 $a_e$，否则预测、压力修正和速度修正之间会失去一致性。

**压力修正与压力亚松弛。** 式（5.14）通常先按当前质量残差直接求解，不再对其矩阵和右端额外施加松弛。求得 $p'$ 后，第 $k$ 次外迭代的压力和速度分别更新为

$$
p^{k+1}=p^k+\alpha_pp',
$$

$$
u_e^{k+1}=u_e^*+d_e^{\alpha}(p_P'-p_E'),
\qquad
v_n^{k+1}=v_n^*+d_n^{\alpha}(p_P'-p_N').
$$

这里压力只接受 $\alpha_pp'$，但速度和界面质量流量使用**完整的** $p'$ 修正。这样才能与式（5.14）的推导一致，使修正后的速度满足当前离散连续性方程。若把速度修正也乘以 $\alpha_p$，对于固定系数只能消除本轮质量不平衡的 $\alpha_p$ 部分，剩余误差要留待后续外迭代处理。类似地，把压力修正方程右端 $b_P$ 直接乘以 $\alpha_p$，并不等价于只对压力场进行亚松弛。

直接对 $p'$ 的代数方程施加松弛还需要保存上一外迭代的 $p'^{\mathrm{old}}$，并采用与动量方程类似的对角项和源项修改；这与常用的压力更新亚松弛不是同一操作。通常没有必要同时重复这两种松弛。无论采用哪种实现，界面流量修正必须使用实际求得的 $p'$ 及与其一致的压力修正系数，不能只缩放压力而保留不相容的流量更新。

**松弛因子的选择。** 稳态 SIMPLE 计算可从 $\alpha_u\approx0.7$、$\alpha_p\approx0.3$ 起步，再根据残差和物理量的变化调整；这些数值只是经验起点，并非适用于所有问题的最优值。减小松弛因子通常能抑制外迭代振荡，但会增加迭代次数；增大松弛因子可能加快收敛，也可能引起压力、速度或密度的振荡甚至发散。SIMPLEC 改进了速度修正系数，通常允许比 SIMPLE 更大的 $\alpha_p$，但仍需结合具体问题验证。

只要最终外迭代真正收敛，固定的亚松弛因子不改变离散方程的收敛解，只改变达到该解的迭代路径。不过，过强的亚松弛会使相邻外迭代的变量变化量很小，即使残差仍然较大，也可能造成“已经收敛”的假象。因此不能仅凭压力或速度更新量判断收敛，还必须检查归一化方程残差、局部和全局质量平衡以及目标物理量。

```text
给定 p、U 和其他场的初值
重复执行外迭代
    更新物性和未松弛的动量离散系数
    按 alpha_u 修改动量对角项和源项，保存松弛后的对角项
    求解各方向动量方程，得到试探速度 U*
    计算界面流量和单元质量残差
    用松弛后的动量对角项组装并求解压力修正方程，得到 p'
    用完整的 p' 修正界面速度、单元速度和界面质量流量
    p = p + alpha_p p'
    求解能量、湍流及其他标量方程
    更新延迟项和物性
    检查残差、全局质量平衡和目标物理量
直到收敛
```

在一次修正后，速度满足的是采用 SIMPLE 近似构造的离散连续性方程，而动量方程因系数更新和压力亚松弛仍可能不完全满足。只有外迭代收敛、$p'\rightarrow0$ 且各方程残差均足够小时，才同时逼近离散动量和连续性方程的解。

### 3.2.4 同位网格上的动量插值

同位网格将速度和压力都存储在单元中心。以 $x$ 方向为例，离散动量方程写为

$$
a_P^u u_P=\sum_{NB}a_{NB}^u u_{NB}+b_P^u
-V_P\left(\frac{\partial p}{\partial x}\right)_P .
\tag{5.20}
$$

定义假拟速度 $\widehat u_P$ 和动量系数 $D_P^u$：

$$
u_P=\widehat u_P-D_P^u\left(\frac{\partial p}{\partial x}\right)_P,
\qquad
\widehat u_P=\frac{\sum_{NB}a_{NB}^uu_{NB}+b_P^u}{a_P^u},
\qquad
D_P^u=\frac{V_P}{a_P^u}.
\tag{5.21}
$$

若只是把 $u_P$、$u_E$ 和单元中心压力梯度分别线性插值到界面，界面速度仍可能无法识别交替压力扰动。Rhie–Chow 动量插值的关键是：**插值假拟速度和动量系数，但在界面上重新使用相邻单元压力构造 $1$–$\delta$ 压差。**

在均匀一维网格上，可写为

$$
u_e=\overline{\widehat u}_e-D_e^u\frac{p_E-p_P}{\delta x_e},
\tag{5.22}
$$

其中上横线表示由两侧单元插值。等价地，

$$
u_e=\overline u_e
+D_e^u\left[
\overline{\left(\frac{\partial p}{\partial x}\right)}_e
-\frac{p_E-p_P}{\delta x_e}
\right].
\tag{5.23}
$$

第二项消除了普通线性插值中的压力解耦，恢复与交错网格相似的界面压力响应。速度修正仍具有局部形式

$$
u_e'=d_e(p_P'-p_E'),
\qquad d_e=\frac{D_e^u}{\delta x_e}.
\tag{5.24}
$$

单元中心速度可根据压力梯度修正，界面压力修正值则可插值到单元中心。用于对流输运的界面质量流量必须由动量插值后的界面速度构造，而不能只由单元中心速度简单平均得到。

### 3.2.5 非结构化网格上的推广

在非结构化网格上，连续性方程写为

$$
\frac{(\rho_P-\rho_P^n)V_P}{\Delta t}
+\sum_{f\in\mathcal F_P}\rho_f\mathbf U_f\cdot\mathbf A_f=0.
\tag{5.25}
$$

令 $\mathbf d_f=\mathbf x_N-\mathbf x_P$、$d_f=\lVert\mathbf d_f\rVert$、$\mathbf e_f=\mathbf d_f/d_f$。一种常用的动量插值形式是

$$
\mathbf U_f=
\overline{\widehat{\mathbf U}}_f
-D_f\left[
\overline{\nabla p}_f+
\left(\frac{p_N-p_P}{d_f}
-\overline{\nabla p}_f\cdot\mathbf e_f\right)\mathbf e_f
\right].
\tag{5.26}
$$

在正交网格上取法向分量即可恢复式（5.22）。非正交项、曲率项和网格畸变修正可通过延迟方式处理。压力修正方程则由 $\mathbf U_f'$ 与压力法向梯度的关系代入式（5.25）获得。实现时应保证压力方程系数、界面速度修正和最终质量流量采用同一套几何与动量系数。式（5.26）在非正交、偏斜网格上的严格形式及松弛无关修正见第3.2.8节。

### 3.2.6 SIMPLEC 与收敛诊断

SIMPLE 忽略了 $\sum a_{NB}u_{NB}'$。SIMPLEC 通过近似 $u_{NB}'\approx u_e'$，把该项的一部分移至左端：

$$
(a_e-\sum_{NB}a_{NB})u_e'
=A_e(p_P'-p_E').
\tag{5.27}
$$

因此可采用

$$
d_e^{\mathrm{SIMPLEC}}
=\frac{A_e}{a_e-\sum_{NB}a_{NB}}
\tag{5.28}
$$

代替 SIMPLE 的 $d_e=A_e/a_e$。这一处理减轻了忽略邻点修正造成的影响，通常可减弱对压力亚松弛的依赖，但实际效果仍取决于系数定义、松弛方式和问题类型。

压力修正收敛不代表整个流场已经收敛。至少应同时检查：

- 单元及全局质量不平衡；
- 各方向动量残差；
- 压力和速度在外迭代之间的变化；
- 能量、湍流量及其他耦合方程残差；
- 流量、压降、升阻力、换热量等目标物理量是否稳定。

### 3.2.7 非结构化同位网格上的有限体积离散细节

前面各节在一维或结构化网格上推导了 SIMPLE 的骨架。本程序（`src/fvm/`、`src/flow/SimpleSolver.cpp`）面向二维任意三角形/四边形混合网格，所有变量（$\mathbf U$、$p$、$k$、$\varepsilon$、$\omega$、$T$、$Y_k$）均存放在单元中心。本节说明从几何量到线性方程组的完整离散流程，这些细节决定了算法在歪斜网格上是否仍具有设计精度。

#### 1. 几何量与加权因子

对内部面 $f$（所有者单元 $P$、邻居单元 $N$），记面积 $A_f$、单位法向量 $\mathbf n_f$（由 $P$ 指向 $N$）、面心 $\mathbf x_f$、$\mathbf d=\mathbf x_N-\mathbf x_P$。定义

$$
\delta_f=\mathbf n_f\cdot\mathbf d,\qquad
w_f=\frac{\lVert\mathbf x_N-\mathbf x_f\rVert}{\lVert\mathbf x_N-\mathbf x_f\rVert+\lVert\mathbf x_f-\mathbf x_P\rVert}.
$$

$\delta_f$ 是两单元心沿面法向的有效距离，$w_f$ 是 $P$ 侧线性插值权重。三角形网格和扭曲四边形网格上，连线 $PN$ 一般**既不垂直于面，也不穿过面心**。设 $PN$ 与面所在直线的交点为 $\mathbf x_{f'}$，则

$$
w'_f=1-\frac{\mathbf n_f\cdot(\mathbf x_f-\mathbf x_P)}{\delta_f},\qquad
\mathbf s_f=\mathbf x_f-\mathbf x_{f'}
$$

分别称为“线上插值权重”和**偏斜向量（skewness vector）**。$\mathbf s_f$ 的大小反映面心偏离单元连线的程度；对规则笛卡尔网格 $\mathbf s_f=0$。程序在每次网格更新后（包括动网格）调用 `recomputeGeometry` 重新计算上述全部量。

#### 2. 梯度重构

梯度用于对流项的二阶重构、非正交修正、湍流产生项以及 Rhie–Chow 插值，有两种实现：

- **Green–Gauss（`gradient = gauss`）**：
  $\nabla\phi_P=\dfrac{1}{V_P}\sum_f\phi_f\mathbf A_f$。面值初始取线性插值 $\phi_f=w_f\phi_P+(1-w_f)\phi_N$，随后进行 2 次“重构校正”迭代，即用上一轮梯度把两侧单元值外推到面心再用 $w_f$ 加权，$\phi_f=w_f[\phi_P+\nabla\phi_P\cdot(\mathbf x_f-\mathbf x_P)]+(1-w_f)[\phi_N+\nabla\phi_N\cdot(\mathbf x_f-\mathbf x_N)]$。边界面上，Dirichlet 边界直接取边界值；非 Dirichlet 边界（零梯度、出口等）则用本单元值加梯度外推到边界面心。该格式与面通量守恒形式互为离散伴随，对压力梯度尤为重要（见第 3.2.9 节）。
- **加权最小二乘（`gradient = least_squares`，默认用于速度和标量）**：最小化
  $\sum_{j}\omega_j(\nabla\phi\cdot\mathbf d_j-\Delta\phi_j)^2$，$\omega_j=\lVert\mathbf d_j\rVert^{-2}$，求和范围为面邻居以及 Dirichlet 边界面（边界面取面心距离），2×2 法方程在每个单元上直接求解；若法方程接近奇异（如只有一个邻居），自动退化为 Green–Gauss。该梯度对线性场精确，与网格形状无关，适合做重构，但它**不满足离散伴随性质**。

**梯度限制器。**二阶迎风重构 $\phi_f=\phi_U+\nabla\phi_U\cdot(\mathbf x_f-\mathbf x_U)$ 在陡峭梯度处会产生新的极值。令 $\phi_{\max},\phi_{\min}$ 为单元及其面邻居的最大、最小值，$\Delta_f=\nabla\phi_P\cdot(\mathbf x_f-\mathbf x_P)$，梯度整体乘以限制因子 $\psi_P=\min_f\psi_f$：

- Barth–Jespersen：$\psi_f=\min\!\big(1,\dfrac{\phi_{\max}-\phi_P}{\Delta_f}\big)$（$\Delta_f>0$）或 $\min\!\big(1,\dfrac{\phi_{\min}-\phi_P}{\Delta_f}\big)$（$\Delta_f<0$），严格保持局部单调，但限制器在光滑极值点处不可微，会拖慢稳态收敛；
- Venkatakrishnan：$\psi_f=\dfrac{a^2+2ab+\varepsilon^2}{a^2+2b^2+ab+\varepsilon^2}$，其中 $a=\phi_{\max}-\phi_P$（$\Delta_f>0$）或 $\phi_P-\phi_{\min}$（$\Delta_f<0$），$b=|\Delta_f|$，$\varepsilon^2=(K\tilde h)^3\phi_{\rm ref}^2$，$K=0.3$，$\tilde h=\sqrt{V_P}/L_\Omega$（$L_\Omega$ 为计算域包围盒对角线），$\phi_{\rm ref}=\max(|\phi_P|,|\phi_{\min}|,|\phi_{\max}|)$。$\varepsilon^2$ 随局部场量大小缩放，避免在量级很小的标量（如 $Y_k\sim10^{-6}$）上因固定 $\varepsilon^2$ 产生欠冲。该函数在极值点处光滑，稳态迭代更容易收敛到机器精度。

配置项为 `gradient_limiter = none | barth_jespersen | venkatakrishnan | minmod | van_leer | van_albada`，$K$ 由 `limiter_smoothness` 设定（缺省 $0.3$）；后三者是按梯度比 $r$ 在每个界面限制重构值的 TVD 限制器，见第3.7.7节式（5.93j）。

#### 3. 对流项：隐式迎风 + 延迟校正二阶迎风

对任一输运量，面质量流量 $F_f=\rho_f\mathbf U_f\cdot\mathbf A_f$。矩阵中总是装配一阶迎风系数（保证对角占优），再把高阶部分作为显式延迟项放在右端：

$$
F_f\phi_f=\underbrace{F_f\phi_{U}}_{\text{隐式}}+\underbrace{F_f\big[\phi_U+\psi_U\nabla\phi_U\cdot(\mathbf x_f-\mathbf x_U)-\phi_U\big]}_{\text{延迟校正（显式）}},
$$

其中 $U$ 为迎风单元，$\psi_U\nabla\phi_U$ 为限制后的梯度。收敛后右端延迟项与隐式部分一致，解为二阶迎风解；未收敛时矩阵始终保持对角占优，因此稳定性与一阶格式相同。速度、$k$、$\varepsilon$、$\omega$、温度和组分共用同一个通用输运方程装配器（`solveScalarTransport`），对流格式与限制器由同一组配置键控制。

#### 4. 扩散项：过松弛分解与偏斜校正

扩散通量 $-\Gamma\nabla\phi\cdot\mathbf A_f$ 需要面法向梯度。把面积向量 $\mathbf A_f=A_f\mathbf n_f$ 分解为沿 $\mathbf d$ 的“正交”部分和余项（Jasak 的**过松弛**取法）：

$$
\mathbf A_f=\boldsymbol\Delta_f+\mathbf k_f,\qquad
\boldsymbol\Delta_f=\frac{A_f}{\delta_f}\mathbf d,\qquad
\mathbf k_f=\mathbf A_f-\boldsymbol\Delta_f .
$$

于是

$$
\Gamma_f\nabla\phi\cdot\mathbf A_f\approx
\underbrace{\Gamma_f\frac{A_f}{\delta_f}(\phi_N-\phi_P)}_{\text{隐式，正的对角占优系数}}
+\underbrace{\Gamma_f\,\overline{\nabla\phi}_f\cdot\mathbf k_f}_{\text{显式非正交修正}} .
$$

隐式系数 $\Gamma_fA_f/\delta_f$ 随非正交角 $\theta$ 增大而增大（$\propto1/\cos\theta$），保证系数矩阵在任意非正交度下仍为 $M$ 矩阵；显式修正项用线性插值的梯度 $\overline{\nabla\phi}_f=w_f\nabla\phi_P+(1-w_f)\nabla\phi_N$ 延迟计算。

**偏斜误差。**上式隐含假定“两点差分 $(\phi_N-\phi_P)/\delta_f$ 对应面心 $\mathbf x_f$ 处的梯度”。实际上两点差分的代表点是连线上的 $\mathbf x_{f'}$。对 $\phi$ 作二阶 Taylor 展开可知，沿面法向的梯度在 $\mathbf x_f$ 与 $\mathbf x_{f'}$ 之间相差

$$
\mathbf n_f\cdot\nabla\phi(\mathbf x_f)-\mathbf n_f\cdot\nabla\phi(\mathbf x_{f'})
\approx\mathbf n_f^{\!\top}\mathbf H\,\mathbf s_f,\qquad
\mathbf H=\nabla\nabla\phi .
$$

在笛卡尔网格上 $\mathbf s_f=0$，该项消失；在**交替对角线剖分的右三角形网格**（本章方腔算例的三角网）上，$\mathbf s_f$ 的方向系统性地沿同一方向，每个面上的误差 $A_f\mathbf n^\top\mathbf H\mathbf s_f=O(h)\cdot O(h)$，对单元求和后与 $V_P\sim h^2$ 同阶，是 $O(1)$ 的**不一致**误差：网格加密后离散通量和仍收敛不到真实散度。程序因此在装配时加入基于 Hessian 的偏斜校正

$$
\mathcal S_f=\Gamma_f\,A_f\,\mathbf n_f^{\!\top}\overline{\mathbf H}_f\,\mathbf s_f,\qquad
\overline{\mathbf H}_f=w'_f\mathbf H_P+(1-w'_f)\mathbf H_N,
$$

其中单元 Hessian $\mathbf H_P$ 由**二次加权最小二乘拟合**得到：模板包含所有共享顶点的邻居单元（以及 Dirichlet 边界面），对每个模板点拟合 $\phi-\phi_P\approx\phi_x\xi+\phi_y\eta+\tfrac12\phi_{xx}\xi^2+\phi_{xy}\xi\eta+\tfrac12\phi_{yy}\eta^2$（5 个未知量，$\xi,\eta$ 为以 $\sqrt{V_P}$ 无量纲化的相对坐标，权重 $1/(\xi^2+\eta^2)$），再取二阶系数除以 $V_P$ 作为 $\mathbf H_P$。若 $5\times5$ 法方程奇异，则该单元取 $\mathbf H_P=\mathbf 0$。

**有界性保护。**偏斜校正是显式、无符号保证的项。在火焰锋面、激波等欠分辨区域，二次拟合得到的 Hessian 可达 $10^{9}\,\mathrm m^{-2}$ 量级，直接加入右端会破坏线性系统（本项目曾因此在 Burke–Schumann 火焰算例首迭代出现 BiCGStab breakdown）。程序把校正量限制为

$$
|\mathcal S_f|\le\Gamma_f\frac{A_f}{\delta_f}\,|\phi_N-\phi_P| ,
$$

即不超过两点差分通量本身；欠分辨区自动退回到普通非正交格式，光滑区则完整保持二阶一致性。多组分方程为保持 $\sum_kJ_k=0$ 的组分闭合，关闭了偏斜校正（`skewCorrection = false`）。配置项 `skew_correction = true|false`（默认 `true`）控制动量方程。

#### 5. 时间离散

瞬态项在每个单元上离散为 $c_0(\rho\phi V)^{n+1}-c_1(\rho\phi V)^{n}-c_2(\rho\phi V)^{n-1}$，系数为：

| 格式 | $(c_0,c_1,c_2)$ | 精度 |
|---|---|---|
| 稳态（`steady`） | $(0,0,0)$，用亚松弛实现伪时间推进 | — |
| 后向 Euler（`euler`/`backward_euler`） | $(1,1,0)/\Delta t$ | 一阶 |
| 二阶后向差分（`bdf2`） | $(3/2,\,2,\,-1/2)/\Delta t$ | 二阶 |

BDF2 在第一个时间步没有 $n-1$ 层数据，自动退化为后向 Euler。动网格（ALE）下体积 $V^{n+1},V^n,V^{n-1}$ 随时间变化，并用扫掠体积通量 $\dot V_f$ 修正面通量，以满足几何守恒律（GCL）。

#### 6. 边界条件的离散

- **Dirichlet**（固定速度、壁面）：扩散通量 $\Gamma A_f/\delta_f\,(\phi_b-\phi_P)$ 整体进入矩阵对角和右端；对流通量直接用边界值。
- **Neumann / 零梯度**：边界值取为单元值，面通量为零；用于梯度重构时采用单元梯度外推。
- **固定压力出口**：压力给定、速度外推；压力修正在该面取 $p'=0$（Dirichlet）。若速度已给定（如入口），则无论压力是否给定，$p'$ 都取齐次 Neumann，因为给定速度的面不允许质量流量被修正。
- **滑移/对称**：法向速度为零，切向速度取单元值。
- **全 Neumann 压力系统**（封闭腔等没有任何给定压力边界的不可压缩算例）：压力修正矩阵奇异，程序把 0 号单元的 $p'$ 固定为零（`pinZero`，同时删去其他行对该列的耦合以保持矩阵对称）以消除常数零空间；此时进出边界的净质量流量必须为零，日志中的 `net_boundary_flux` 即用于检查这一相容条件。

#### 7. 线性代数求解器

所有线性系统通过 PETSc 串行求解：动量、能量、湍流及组分方程默认用 `bcgs`（BiCGStab）+ `ilu`；不可压缩压力修正方程矩阵对称正定，默认 `cg + icc`，当网格超过 $10^4$ 单元时改用代数多重网格 `cg + gamg`。可压缩流的压力修正矩阵含对流项，不对称，采用 `bcgs + ilu`。可用 `momentum_ksp/pc`、`pressure_ksp/pc`、`turbulence_ksp/pc` 等键覆盖；相对容差 `linear_tolerance` 与绝对容差 `linear_absolute_tolerance`，迭代上限 `maximum_linear_iterations`。ICC 预条件的 CG 迭代次数随网格加密约按 $O(1/h)$ 增长，GAMG 基本与网格无关：在 $601\times41$ 的后台阶网格上，压力方程每个外迭代的线性迭代数由约 200 降到 11–38，总墙钟时间缩短约 1.8 倍，两种预条件得到的流场一致。

### 3.2.8 完整的 Rhie–Chow 动量插值

#### 1. 非正交与偏斜一致的形式

3.2.5 节的式（5.26）只给出了正交情形。本程序采用的完整形式由三项组成：

$$
\mathbf U_f\!\cdot\!\mathbf n_f=
\underbrace{\big[\overline{\mathbf U}_f+\overline{\nabla\mathbf U}_f\,\mathbf s_f\big]\!\cdot\!\mathbf n_f}_{\text{偏斜校正的线性插值}}
\;-\;\overline D_f\left[\frac{(p_N-p_P)-\overline{\nabla p}_f\cdot\mathbf d}{\delta_f}-\overline{b}_f\right]
\;+\;\underbrace{(1-\alpha_u)\big[\hat F_f^{\,\mathrm{old}}-\overline{\mathbf U}^{\mathrm{old}}_f\!\cdot\!\mathbf n_f\big]}_{\text{Majumdar 松弛修正}}
\tag{5.28a}
$$

其中 $\overline D_f=w_f\dfrac{V_P}{a_P}+(1-w_f)\dfrac{V_N}{a_N}$，$a_P$ 为**已按 $\alpha_u$ 松弛**的动量对角系数；$\overline b_f$ 是界面体积力（浮力、表面张力）的压力型跳跃，单相无体积力时为零；$\hat F_f^{\rm old}=F_f^{\rm old}/(\rho_fA_f)$ 为上一次外迭代的界面法向速度。

压差项的写法是关键。压力修正方程的扩散系数取 $A_f/\delta_f$（过松弛分解的隐式部分），因此界面压差必须写成“紧致差分减去同一几何下的插值梯度”：

$$
\frac{(p_N-p_P)-\overline{\nabla p}_f\cdot\mathbf d}{\delta_f}.
$$

对任意线性压力场 $p=\mathbf g\cdot\mathbf x$，$(p_N-p_P)=\mathbf g\cdot\mathbf d$，上式**在任意非正交网格上恒为零**，Rhie–Chow 项只作用于高频（棋盘）分量。早期实现使用 $(p_N-p_P)/\delta_f-\overline{\nabla p}_f\cdot\mathbf n_f$，两者在 $\mathbf d\nparallel\mathbf n$ 时相差 $\mathbf g\cdot(\mathbf d/\delta_f-\mathbf n)\neq0$，即对一个线性压力场也引入了非零的“人工压力扩散”；在非正交角较大（$>45^\circ$）的网格上它会造成压力—速度解耦，严重时发散，也会使结果依赖于松弛因子。与压力方程不一致的边界处理 $\delta_f/\lVert\mathbf d\rVert^2$ 缩放同样被去掉，边界面统一写成 $\overline D\,[\,(p_b-p_P)-\nabla p_P\cdot\mathbf d_b\,]/\delta_b$。

偏斜校正项 $\overline{\nabla\mathbf U}_f\mathbf s_f$ 把线性插值的代表点从 $\mathbf x_{f'}$ 移到面心 $\mathbf x_f$，使对流通量在偏斜网格上同样是二阶一致的；$\overline{\mathbf U}_f$ 用线上权重 $w'_f$ 插值，梯度用最小二乘速度梯度。

#### 2. 为什么需要 Majumdar（Choi）松弛修正

稳态 SIMPLE 中动量方程是带亚松弛求解的：

$$
\frac{a_P}{\alpha_u}\mathbf U_P=\sum a_{nb}\mathbf U_{nb}+\mathbf b-V\nabla p+\frac{1-\alpha_u}{\alpha_u}a_P\mathbf U_P^{\rm old}.
$$

按 Rhie–Chow 的推导，界面速度需要把该方程除以 $a_P/\alpha_u$ 后插值，得到的压力系数为 $\alpha_uV/a_P$，同时多出一项 $(1-\alpha_u)\overline{\mathbf U}^{\rm old}_f$。若界面通量 $F^{\rm old}_f$ 与 $\overline{\mathbf U}^{\rm old}_f$ 不相等（通常如此，因为 $F^{\rm old}_f$ 已含 Rhie–Chow 平滑），收敛时该项并不消失，于是**收敛解依赖于 $\alpha_u$**——同一网格、同一方程却因松弛因子不同而得到不同流场。Majumdar（1988）与 Choi（1999）的解决办法是在界面速度中补上 $(1-\alpha_u)[F_f^{\rm old}-\overline{\mathbf U}_f^{\rm old}\cdot\mathbf n_f A_f]$，使松弛项恰好抵消，收敛时 $F^{\rm old}=F$ 且结果与 $\alpha_u$ 无关。程序默认在稳态计算中启用（`rhie_chow_relaxation_correction = true`；瞬态计算的时间步长项 $1/\Delta t$ 起同样作用，由 Choi 型时间项处理）。

用方腔 $Re=100$（正方形四边形网格，SIMPLEC，$\alpha_p=1$，容差 $10^{-10}$）检验，中心速度 $u(0.5,0.5)$ 随 $\alpha_u$ 的变化为：

| 网格 | $\alpha_u$ | 无修正 | 有修正 |
|---|---:|---:|---:|
| $10\times10$ | 0.5 | $-0.17950$ | $-0.17902$ |
| $10\times10$ | 0.9 | $-0.17910$ | $-0.17902$ |
| $20\times20$ | 0.5 | $-0.19987$ | $-0.19984$ |
| $20\times20$ | 0.9 | $-0.19985$ | $-0.19984$ |
| $40\times40$ | 0.5/0.7/0.9 | $-0.20673$ | $-0.20673$ |

无修正时松弛因子在极粗网格上造成 $4\times10^{-4}$（约 $0.2\%$）的偏差；加入修正后不同 $\alpha_u$ 的结果在 $10^{-5}$ 以内一致。对本算例，网格加密后 Rhie–Chow 平滑项本身迅速变小，差别随之消失；该修正的价值在于使收敛解只由离散格式决定，因此稳态计算默认启用（本项目未逐一量化其他算例中的影响）。

### 3.2.9 压力梯度格式、压力修正方程的组装与 SIMPLEC

#### 1. 动量方程中的压力梯度应使用 Green–Gauss

动量源项 $-V_P\nabla p_P$ 以及 Rhie–Chow 中的 $\overline{\nabla p}_f$ 都需要单元压力梯度。直觉上最小二乘梯度对线性场精确、与网格形状无关，应优于 Green–Gauss；但对压力这一特殊变量，结果相反。取二维通道 Poiseuille 流（平均速度 $\bar U=1$、$H=1$、$\mu=0.01$，精确压力梯度 $\mathrm dp/\mathrm dx=-12\mu\bar U/H^2=-0.12$），在对角剖分的三角形网格（长度 $2H$，$N$ 为沿 $H$ 的分段数）上收敛后，用 $0.5\le x\le1.5$ 的中线压力拟合斜率：

| 压力梯度格式 | $N=20$（1600 单元） | $N=40$（6400 单元） | 相对误差（$N=20\to40$） |
|---|---:|---:|---|
| 最小二乘 | $-0.1339$ | $-0.1306$ | $+11.6\%\to+8.9\%$（几乎不随加密收敛） |
| Green–Gauss | $-0.1183$ | $-0.1195$ | $-1.4\%\to-0.4\%$（二阶收敛） |

对这一差别的解释是守恒性：Green–Gauss 梯度满足 $V_P\nabla p_P=\sum_fp_f\mathbf A_f$，同一个内部面在相邻两单元中以大小相等、方向相反的力出现，对全域求和后只剩边界项，即“动量方程中的压力力”与“连续性方程中的面通量”互为离散伴随，这正是同位网格上压力—速度耦合不产生虚假力的条件。最小二乘梯度不具备这一性质：在三角形网格上，它给出的单元压力力之和与面压力通量之和不再对应，残差表现为与网格相关的虚假压力力，Rhie–Chow 项也无法完全消除（上表为数值实验结果，在四边形结构网格上两者没有这一差别）。因此程序引入单独的配置项

```text
gradient          = least_squares   # 速度、湍流量、温度等的梯度（二阶重构）
pressure_gradient = gauss           # 压力梯度；缺省：含三角形单元的网格取 gauss，纯四边形网格取 gradient
```

在方腔三角形网格（$40\times40$ 对角剖分，$Re=100$，SIMPLEC）上，最小二乘压力梯度给出 $u(0.5,0.5)=-0.2239$，换用 Green–Gauss 后为 $-0.2051$（Ghia 值 $-0.2058$，细网格参考值 $-0.2087$，见第 3.2.11 节），两者相差 $9\%$。对纯结构四边形网格两种梯度结果一致，因此程序对只含四边形的网格保持用户选择的 `gradient`，以不改变既有算例的结果。

#### 2. 压力修正方程

记 $\dot m_f^*=\rho_fA_f\mathbf U_f^*\cdot\mathbf n_f$ 为由式（5.28a）得到的试探质量流量，$D^c_P$ 为速度修正系数（SIMPLE：$V_P/a_P$；SIMPLEC：见下文），界面值 $D^c_f=w_fD_P^c+(1-w_f)D_N^c$。对每个单元，令修正后的质量流量

$$
\dot m_f=\dot m_f^*+\dot m_f',\qquad
\dot m_f'=-\rho_fD^c_f\frac{A_f}{\delta_f}\,(p_N'-p_P')+\text{(非正交延迟项)}
$$

并要求 $\sum_f\dot m_f=0$（稳态不可压缩），得

$$
\sum_f\rho_fD^c_f\frac{A_f}{\delta_f}\,(p_P'-p_N')=-\sum_f\dot m_f^* .
$$

方程的右端恰为当前质量残差，左端为对称正定（或经边界处理后对称半正定）的离散 Laplace 矩阵。非正交部分 $\rho_fD_f^c\,\overline{\nabla p'}_f\cdot\mathbf k_f$ 放在右端延迟计算；由于收敛时 $p'\to0$，延迟处理不改变收敛解的质量守恒，只影响收敛速度。

求得 $p'$ 后依次更新：

$$
p\leftarrow p+\alpha_pp',\qquad
\mathbf U_P\leftarrow\mathbf U_P^*-D^c_P\nabla p'_P,\qquad
\dot m_f\leftarrow\dot m_f^*+\dot m_f' .
$$

注意速度和质量流量使用**完整**的 $p'$，只有压力场乘 $\alpha_p$；单元速度修正中的 $\nabla p'_P$ 用最小二乘或 Green–Gauss 梯度（含 Dirichlet $p'=0$ 的边界条件）。可压缩流在上式中加入 $\Psi_P V_P/\Delta t$ 的存储项及压力对流项（见第 3.7.4 节）。

#### 3. SIMPLEC 的程序实现

SIMPLEC 把速度修正系数改为 $D^c_P=V_P/(a_P^{\alpha}-\sum_{nb}a_{nb})$，其中 $a_P^{\alpha}=a_P/\alpha_u$ 是松弛后的对角系数。程序在每次动量装配之后立即计算

$$
D^c_P=\frac{V_P}{\max\!\big(a_P^{\alpha}-\sum_{nb}|a_{nb}|,\;0.05\,a_P^{\alpha}\big)} .
$$

下限 $0.05\,a_P^\alpha$ 防止松弛因子趋近 $1$、对流—扩散近似平衡时分母趋于零（$D^c_P$ 最多被放大到 $V_P/(0.05a_P^\alpha)$，即 SIMPLE 值的 $20$ 倍）。配置：

```text
pressure_velocity_coupling = simplec     # simple（缺省）| simplec
velocity_relaxation        = 0.9         # SIMPLEC 推荐 0.9–0.95
pressure_relaxation        = 1.0         # SIMPLEC 可取 1
```

SIMPLE 通常取 $\alpha_u+\alpha_p\approx1$（例如 $0.7+0.3$）；SIMPLEC 的修正已补偿了被忽略的邻点项，$\alpha_p=1$ 即可。在方腔 $Re=100$ 上（容差 $10^{-9}$，同一网格）：

| 网格 | SIMPLE（$\alpha_u=0.7,\alpha_p=0.3$） | SIMPLEC（$\alpha_u=0.9,\alpha_p=1$） | $u(0.5,0.5)$ |
|---|---:|---:|---|
| $40\times40$ 四边形 | 917 次外迭代 | 273 次 | 两者均为 $-0.20673$ |
| $40\times40$ 三角形 | 2390 次外迭代 | 691 次 | 两者均为 $-0.20508$ |

两种算法收敛到同一结果（到 $10^{-5}$ 以内），SIMPLEC 只是把外迭代次数减少到约三分之一。

### 3.2.10 松弛、收敛判据与鲁棒性要点

1. **松弛因子的搭配。**SIMPLE：$\alpha_u\in[0.5,0.8]$，$\alpha_p\approx1-\alpha_u$（$\alpha_u+\alpha_p\approx1$ 时 SIMPLE 的收敛行为与 SIMPLEC 相近）。SIMPLEC：$\alpha_u=0.9\sim0.95$，$\alpha_p=1$。湍流量、温度、组分的松弛因子一般取 $0.3\sim0.8$。
2. **收敛判据。**外迭代同时要求：最大单元速度变化 $\max|\Delta\mathbf U|<$ `tolerance`（默认 $10^{-6}$）；最大压力变化 $<$ `tolerance`；最大单元质量不平衡 $<$ `continuity_tolerance`（默认 $10^{-8}$）；以及能量、湍流、组分各自的容差（`energy_tolerance`、`turbulence_tolerance`、`species_tolerance`，缺省取 `tolerance`）。**这些变化量是相邻两次外迭代之间的差，亚松弛越强、网格越细，单步变化越小**，只用宽松的 `tolerance` 容易在流场尚未收敛时提前终止（“假收敛”）。本章新算例统一采用 `tolerance = 10^{-9}`、`continuity_tolerance = 10^{-10}`，并以阻力、再附长度、极值速度等积分量确认收敛。
3. **残差监控。**日志每 `log_interval` 步打印动量、连续性及标量方程残差和线性迭代数；`*_summary.csv` 记录迭代数、最大单元质量不平衡、净边界通量、是否收敛，供自动验证脚本使用。
4. **初场与边界相容性。**封闭腔全 Neumann 压力系统要求边界质量流量总和为零；入口给定速度、出口给定压力时总流量由入口确定，压力修正在出口取 $p'=0$。
5. **网格质量。**最大非正交角 $\theta_{\max}$ 对稳定性和精度影响最大。采用上述 Rhie–Chow 一致形式和过松弛分解后，最大非正交角约 $73^\circ$ 的圆柱 O 型网格（旧版算例）仍可稳定收敛；更大的非正交角应通过局部加密或重新剖分消除。

### 3.2.11 不可压缩层流经典算例：网格收敛研究

层流基准的价值不在于“某一网格上与参考值差几个百分点”，而在于**随网格加密误差是否按设计精度下降并收敛到文献值**。本项目通过 `make validate-laminar`（`cases/validate_laminar.py`）对四类经典问题各生成 3—4 套逐级加密的网格，统一采用下列设置并自动比较：

- 不可压缩 SIMPLEC（`pressure_velocity_coupling = simplec`），$\alpha_u=0.9$、$\alpha_p=1$；二阶迎风延迟校正对流，最小二乘梯度（速度），压力梯度按第3.2.9节取 Green–Gauss（三角形网格）；含 Majumdar 修正和偏斜修正；
- 收敛判据 `tolerance = 1e-9`、`continuity_tolerance = 1e-10`，线性求解相对容差 $10^{-9}$；
- 评价量取每个基准文献公认的高分辨率数据（中心线极值、再附长度、阻力系数与分离角），而不是低分辨率实验/数值表中的离散点。

自动检验标准为：中心线极值误差随加密下降且最细网格不超过 $0.5\%$；后台阶 $x_1,x_2,x_3$ 的最细网格误差小于 $5\%$ 且 $x_1$ 误差随加密下降；圆柱 $C_d$ 与 Dennis–Chang 差 $2\%$ 以内、分离角差 $1.5^\circ$ 以内、回流长度与 Fornberg 差 $8\%$ 以内、$|C_l|<10^{-4}$；所有算例收敛且单元质量不平衡与边界净通量小于 $10^{-8}$。运行结果、数据表与图形保存在 `validation/laminar_metrics.csv`、`validation/laminar_validation.md` 和 `validation/figures/laminar_*.svg`。

#### 1. 顶盖驱动方腔流（$Re=100$）

- **算例描述**：单位正方形腔 $[0,1]^2$，顶盖速度 $(1,0)$，其余三壁无滑移，$\rho=1$、$\mu=0.01$（$Re=UL/\nu=100$），压力全 Neumann，用单个参考压力消除常数零空间。分别生成 $n\times n$ 的**均匀四边形**网格与对角剖分的**三角形**网格（$n=20,40,80$，三角形网格含 $2n^2$ 个单元，面心偏离两单元中心连线，偏斜显著），用来检验同一算法对网格拓扑的不敏感性。
- **参考值**：Ghia 等（1982）的中心线表是最常引用的数据，但它是 $129\times129$ 网格上的数值解，并非网格无关解，在 $Re=100$ 时与后来的高分辨率结果有可见差异，因此严格的收敛判据取高分辨率文献的中心线极值：$u_{\min}=-0.2140$（$y\approx0.4586$）、$v_{\max}=0.1796$（$x\approx0.2370$）、$v_{\min}=-0.2538$（$x\approx0.8100$）（Erturk 等，2005；Marchi 等，2009）；Ghia 表仅用 RMS 偏差作宽松检查。

| 网格 | 单元数 | 外迭代 | $u_{\min}$ 误差 | $v_{\max}$ 误差 | $v_{\min}$ 误差 | $u(0.5,0.5)$ |
|---|---:|---:|---:|---:|---:|---:|
| 四边形 $n=20$ | 400 | 130 | 3.69% | 4.88% | 3.95% | -0.20162 |
| 四边形 $n=40$ | 1,600 | 273 | 0.89% | 1.09% | 0.74% | -0.20718 |
| 四边形 $n=80$ | 6,400 | 889 | 0.20% | 0.26% | 0.14% | -0.20866 |
| 三角形 $n=20$ | 800 | 217 | 5.31% | 6.02% | 3.97% | -0.19715 |
| 三角形 $n=40$ | 3,200 | 691 | 1.36% | 1.46% | 0.93% | -0.20597 |
| 三角形 $n=80$ | 12,800 | 2,388 | 0.34% | 0.34% | 0.22% | -0.20835 |

- **结果与分析**：三类极值的误差在两种网格拓扑上都以接近二阶的速率下降（以 $u_{\min}$ 为例，四边形网格的观测阶 2.06、2.15，三角形网格 1.97、2.01），$n=80$ 时四边形网格的三个极值误差为 $0.199\%/0.259\%/0.144\%$，三角形网格（单元数为四边形的两倍）为 $0.338\%/0.345\%/0.224\%$。$u(0.5,0.5)$ 由 -0.2016、-0.2072 收敛到 -0.2087，高于 Ghia 表值 $-0.20581$ 的绝对值约 $1.4\%$，与 Ghia 表对高分辨率解的系统性偏差同向。与 Ghia 中心线表的 RMS 偏差（$n=80$ 四边形）：$u$ 为 0.0021、$v$ 为 0.0050，这个偏差量级来自 Ghia 表自身的精度，而不是离散误差，所以只作宽松检查。SIMPLEC 在 $80\times80$ 上仅需 889（四边形）和 2,388（三角形）次外迭代；最大单元质量不平衡不超过 $1.6\times10^{-12}$。
- **关键机制**：三角形方腔对 $p$ 的最小二乘梯度不一致，本章第3.2.9节改用 Green–Gauss 压力梯度后，$n=40$ 的 $u(0.5,0.5)$ 由 $-0.2239$ 修正为 $-0.2051$。

![方腔中心线速度与参考解对比](../validation/figures/laminar_cavity_profiles.svg)

**图5.0a** $Re=100$ 与 $Re=1000$ 方腔中心线速度分布与参考数据的对比。

![方腔极值误差的网格收敛](../validation/figures/laminar_cavity_convergence.svg)

**图5.0b** 方腔中心线极值误差随网格加密的收敛（四边形与三角形网格；$Re=1000$ 采用 $\tanh$ 壁面加密网格）。

#### 2. 顶盖驱动方腔流（$Re=1000$）

- **算例描述**：同上，$\mu=0.001$。$Re=1000$ 的壁面剪切层和角涡很薄，均匀网格效率低，采用双向 $\tanh$ 壁面加密的四边形网格（拉伸参数 $\beta=2$，$n=32,64,128$）。参考值取 Botella 与 Peyret（1998）的谱方法结果：$u_{\min}=-0.3885698$、$v_{\max}=0.3769447$、$v_{\min}=-0.5270771$。

| 网格 | 单元数 | 外迭代 | $u_{\min}$ 误差 | $v_{\max}$ 误差 | $v_{\min}$ 误差 | $u(0.5,0.5)$ |
|---|---:|---:|---:|---:|---:|---:|
| $n=32$ | 1,024 | 617 | 6.56% | 6.76% | 3.11% | -0.05928 |
| $n=64$ | 4,096 | 697 | 0.95% | 0.898% | 0.647% | -0.06129 |
| $n=128$ | 16,384 | 1,368 | 0.11% | 0.116% | 0.0941% | -0.06182 |

- **结果与分析**：$n=128$ 时 $u_{\min}=-0.3881$、$v_{\max}=0.3765$、$v_{\min}=-0.5266$，与谱方法结果分别只差 $0.11\%$、$0.12\%$、$0.094\%$，$u_{\min}$ 误差的观测阶为 2.79 与 3.11（高于 $2$：$n=32$ 尚未进入渐近区，高 $Re$ 需要足够的壁面分辨率，并且参考值本身是谱方法解）。$u(0.5,0.5)=-0.0618$（Ghia 表 $-0.0608$）。外迭代数 617—1,368，说明 SIMPLEC 对 $Re$ 提高和网格拉伸都保持稳定。

#### 3. 后台阶分离流（$Re=800$，Gartling 基准）

- **算例描述**：Gartling（1990）后向台阶基准，扩张比 $2:1$。计算域为 $[0,30]\times[0,1]$ 的矩形通道（下游通道高度 $H=1$，台阶高度 $0.5$），入口位于 $x=0$、$y\in[0.5,1]$（高度 $0.5$），给定充分发展抛物线剖面 $u=24(y-0.5)(1-y)$（平均速度 $1$、峰值 $1.5$），$\nu=1/800$（$Re=U_{\rm mean}H/\nu=800$，$H$ 为下游通道高度，等于入口高度的两倍），出口位于 $x=30$（压力 $p=0$），其余壁面无滑移。用均匀四边形网格 $301\times21$、$601\times41$、$1201\times81$（节点数）计算。参考值（以 $H$ 计）：下壁再附长度 $x_1=6.10$，上壁分离点 $x_2=4.85$，上壁再附点 $x_3=10.48$（相当于 $12.2$、$9.7$、$20.96$ 个台阶高度）。

| 网格 | 单元数 | 外迭代 | $x_1$（参考 6.10） | $x_2$（参考 4.85） | $x_3$（参考 10.48） |
|---|---:|---:|---:|---:|---:|
| $301\times21$ | 6,000 | 755 | 5.452（10.6%） | 4.225（12.9%） | 10.586（1.0%） |
| $601\times41$ | 24,000 | 1,428 | 5.924（2.9%） | 4.678（3.5%） | 10.666（1.8%） |
| $1201\times81$ | 96,000 | 3,318 | 6.052（0.8%） | 4.806（0.9%） | 10.592（1.1%） |

- **结果与分析**：下壁再附长度 $x_1$ 随加密单调增长：5.452、5.924、6.052，误差由 10.6% 降至 0.78%；相邻两次加密的增量之比为 3.69（二阶收敛对应 $4$），Richardson 外推值 $x_1^{\infty}\approx6.100$，与参考 $6.10$ 相差不到 $0.2\%$。上壁分离点 $x_2$（4.225、4.678、4.806）同样以接近二阶的速率收敛，外推值 $4.855$（参考 $4.85$）。上壁再附点 $x_3$ 位于离台阶 $10$ 倍高度以外、分离泡既长又薄，三套网格的值（10.586、10.666、10.592）围绕参考值 $10.48$ 在 $1\%\text{–}2\%$ 内波动而不是单调收敛，说明它主要由下游剖面的缓慢调整决定，$x_1,x_2$ 才是网格收敛的可靠指标。这个算例也说明为什么要做加密研究：最粗的 $301\times21$ 网格（沿通道高度 $20$ 个单元）把 $x_1$ 低估约 $10\%$，而 $1201\times81$ 网格（沿通道高度 $80$ 个单元）的外迭代数（3,318）约为粗网格的 4.4 倍。此前 $4{,}896$ 个三角形单元、$Re=100$ 的旧算例只能做定性检验，没有可比较的文献再附长度。

![后台阶壁面速度符号变化](../validation/figures/laminar_backstep_wall_shear.svg)

**图5.0c** 后台阶 $Re=800$ 下下壁与上壁近壁速度及其过零点（再附/分离位置）随网格加密的变化。

#### 4. 稳态圆柱绕流（$Re=40$）

- **算例描述**：直径 $D=1$ 的圆柱置于半径 $R=50D$ 的圆形外域中心（旧版算例为 $[-4,16]\times[-4,4]$ 的矩形域，阻塞比 $12.5\%$，外边界离圆柱过近，远场边界条件会明显影响阻力和尾涡长度，因此不再用于定量比较）。外圆左半（$x<0$）为来流入口 $\mathbf U=(1,0)$，右半为 $p=0$ 出口，圆柱表面无滑移，$\rho=1$、$\mu=0.025$（$Re=UD/\nu=40$）。采用 O 型四边形网格（周向 $N_\theta$ 个单元，径向 $N_r$ 层，首层高度 $h_1$ 按指数拉伸），四级加密：粗 $64\times40$（$h_1=0.02$）、中 $96\times60$（$0.01$）、细 $192\times90$（$0.005$）、超细 $288\times130$（$0.0035$）。
- **力与分离角的二阶积分**：表面力用 `wall_force_reconstruction = true` 的壁面外推压力 $p_w=p_P+\nabla p_P\cdot(\mathbf x_w-\mathbf x_P)$ 和法向速度差剪应力 $\tau_w=\mu(\mathbf u_P-\mathbf u_w)_t/\delta_n$ 计算，避免了零阶壁压（直接取单元值）在拉伸网格上的 $O(h)$ 误差；并输出沿壁面的压力和剪应力分布（`wall_distribution_output = true`）以得到分离角。
- **参考值**：Dennis 与 Chang（1970）$C_d=1.522$、回流长度 $L/D=2.35$、分离角 $53.8^\circ$（自后驻点量起）；Fornberg（1980）$C_d=1.498$、$L/D=2.24$；Coutanceau 与 Bouard（1977）$L/D=2.13$、$53.5^\circ$。不同参考文献之间本身相差 $1.5\%$（$C_d$）至 $10\%$（$L/D$），因此判据取 $C_d$ 与 Dennis–Chang 差 $2\%$ 以内、分离角差 $1.5^\circ$ 以内、$L/D$ 与 Fornberg 差 $8\%$ 以内。

| 网格 | 单元数 | 外迭代 | $C_d$ | $C_{d,p}$ | $C_{d,v}$ | 分离角 $\theta_s$ | 回流长度 $L/D$ | $|C_l|$ |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 粗 | 2,560 | 159 | 1.5305 | 1.0073 | 0.5231 | 53.16° | 1.917 | $2\times10^{-10}$ |
| 中 | 5,760 | 221 | 1.5213 | 0.9987 | 0.5226 | 53.39° | 2.099 | $2\times10^{-9}$ |
| 细 | 17,280 | 539 | 1.5142 | 0.9930 | 0.5212 | 53.61° | 2.211 | $2\times10^{-9}$ |
| 超细 | 37,440 | 1,042 | 1.5133 | 0.9921 | 0.5212 | 53.65° | 2.235 | $2\times10^{-9}$ |

- **结果与分析**：$C_d$ 由 1.5305 单调降至 1.5133，与 Dennis–Chang 值相差 $0.57\%$、介于 Fornberg（$1.498$）与 Dennis–Chang（$1.522$）两个文献值之间；分离角从 53.16° 增至 53.65°，与文献 $53.5^\circ\text{–}53.8^\circ$ 吻合；回流长度由 1.917 增至 2.235（文献 $2.13\text{–}2.35$）。升力系数由对称性应恒为零，数值上为 $10^{-9}$ 量级，说明表面力积分和流场都保持了关于尾流轴的对称。压力阻力约占总阻力的 $66\%$，黏性阻力约占 $34\%$。粗网格的尾涡明显偏短，说明回流长度对网格分辨率最敏感——$L/D$ 需要 $17{,}280$ 个单元以上才进入文献范围。

![圆柱壁面压力与剪应力分布](../validation/figures/laminar_cylinder_wall.svg)

**图5.0d** 圆柱壁面压力与剪应力分布（自后驻点量起的角度）；剪应力过零点即分离角。

| 层流基准 | 最细网格误差 | 收敛阶 | 说明 |
|---|---|---|---|
| 方腔 $Re=100$（四边形 / 三角形） | 极值误差 $\le0.259\%$ / $\le0.345\%$ | $\approx2$ | 与网格拓扑无关 |
| 方腔 $Re=1000$ | 极值误差 $\le0.12\%$ | $2\text{–}3$ | $\tanh$ 壁面加密 |
| 后台阶 $Re=800$ | $x_1,x_2$ 误差 $\le 0.92\%$，$x_3$ 误差 $1.07\%$ | — | 长度由近壁速度过零点估计 |
| 圆柱 $Re=40$ | $C_d$ 差 $0.57\%$，$\theta_s$ 差 $0.15^\circ$ | — | $C_l\approx0$ |

## 3.3 雷诺平均模拟与标准 $k$–$\varepsilon$ 模型

### 3.3.1 湍流的多尺度性与模拟层级

湍流具有非线性、多尺度、不规则脉动和强耗散等特征。大尺度涡从平均流动获得能量，能量通过级串向小尺度传递，最终在黏性尺度上转化为内能。在惯性子区，经典理论给出能谱的 $-5/3$ 波数标度。

按解析尺度的不同，主要数值方法包括：

| 方法 | 直接解析的内容 | 需要建模的内容 | 主要特点 |
|---|---|---|---|
| DNS | 全部湍流尺度 | 无湍流封闭模型 | 网格需达到 Kolmogorov 耗散尺度，成本极高 |
| LES | 大尺度及惯性区以上的主要涡结构 | 亚格子尺度 | 瞬态三维计算，适合研究涡结构和非定常过程 |
| RANS | 统计平均流动 | 整个湍流谱的影响 | 工程成本低，但依赖封闭模型 |

URANS 在 RANS 封闭基础上求解随时间变化的平均场，可以描述大尺度非定常运动，但并不等同于直接解析全部湍流脉动。

### 3.3.2 雷诺分解与 RANS 方程

将瞬时变量分解为平均量和脉动量：

$$
u_i=U_i+u_i',\qquad p=P+p',
\qquad \overline{u_i'}=0.
\tag{5.29}
$$

平均算子满足

$$
\overline{U_i}=U_i,\qquad
\overline{\varphi_1\varphi_2}
=\Phi_1\Phi_2+\overline{\varphi_1'\varphi_2'},
\tag{5.30}
$$

并且在通常的连续时间平均意义下可与时间、空间微分交换顺序。对不可压缩 Navier–Stokes 方程取平均，得到

$$
\frac{\partial U_i}{\partial x_i}=0,
\tag{5.31}
$$

$$
\rho\left(\frac{\partial U_i}{\partial t}
+U_j\frac{\partial U_i}{\partial x_j}\right)
=-\frac{\partial P}{\partial x_i}
+\frac{\partial}{\partial x_j}
\left[2\mu S_{ij}-\rho\overline{u_i'u_j'}\right]+S_i,
\tag{5.32}
$$

其中平均应变率张量为

$$
S_{ij}=\frac12\left(
\frac{\partial U_i}{\partial x_j}
+\frac{\partial U_j}{\partial x_i}\right).
\tag{5.33}
$$

新增项 $-\rho\overline{u_i'u_j'}$ 称为雷诺应力。该张量对称，共有六个独立分量，但 RANS 方程本身不能确定它们，这就是封闭问题。

### 3.3.3 Boussinesq 涡黏假设

Boussinesq 假设把雷诺应力的偏量部分与平均应变率联系起来：

$$
-\rho\overline{u_i'u_j'}
=2\mu_t\left(S_{ij}-\frac13S_{kk}\delta_{ij}\right)
-\frac23\rho k\delta_{ij},
\tag{5.34}
$$

其中

$$
k=\frac12\overline{u_i'u_i'}
=\frac12\left(\overline{u'^2}+\overline{v'^2}+\overline{w'^2}\right)
\tag{5.35}
$$

为湍动能，$\mu_t$ 为湍流或涡黏系数。不可压缩时 $S_{kk}=0$。将式（5.34）代入 RANS 方程后，偏应变部分表现为有效黏度

$$
\mu_{\mathrm{eff}}=\mu+\mu_t,
\tag{5.36}
$$

而 $-\frac23\rho k\delta_{ij}$ 的散度可并入修正压力。涡黏模型根据确定 $\mu_t$ 所需的附加方程数量，可分为零方程、一方程和双方程模型等。

### 3.3.4 标准 $k$–$\varepsilon$ 模型

标准 $k$–$\varepsilon$ 模型通过湍动能 $k$ 和耗散率 $\varepsilon$ 构造湍流时间与长度尺度：

$$
\mu_t=C_\mu\rho\frac{k^2}{\varepsilon}.
\tag{5.37}
$$

其输运方程为

$$
\frac{\partial\rho k}{\partial t}
+\frac{\partial\rho U_jk}{\partial x_j}
=\frac{\partial}{\partial x_j}
\left[\left(\mu+\frac{\mu_t}{\sigma_k}\right)
\frac{\partial k}{\partial x_j}\right]
+P_k-\rho\varepsilon,
\tag{5.38}
$$

$$
\frac{\partial\rho\varepsilon}{\partial t}
+\frac{\partial\rho U_j\varepsilon}{\partial x_j}
=\frac{\partial}{\partial x_j}
\left[\left(\mu+\frac{\mu_t}{\sigma_\varepsilon}\right)
\frac{\partial\varepsilon}{\partial x_j}\right]
+C_{\varepsilon1}\frac{\varepsilon}{k}P_k
-C_{\varepsilon2}\rho\frac{\varepsilon^2}{k}.
\tag{5.39}
$$

$P_k$ 为由平均剪切产生的湍动能生成项。采用涡黏封闭时，可写为

$$
P_k=-\rho\overline{u_i'u_j'}\frac{\partial U_i}{\partial x_j}.
\tag{5.40}
$$

常用高雷诺数常数为 $C_\mu=0.09$、$C_{\varepsilon1}=1.44$、$C_{\varepsilon2}=1.92$、$\sigma_k=1.0$、$\sigma_\varepsilon=1.3$。不同模型变体可调整常数并增加阻尼函数、可实现性约束或浮力项。

$k$ 方程具有清晰的生成—输运—耗散结构。$\varepsilon$ 方程虽可从脉动方程推导，但包含大量高阶相关项，工程形式主要通过量纲类比、实验和 DNS 数据封闭。

### 3.3.5 近壁处理与适用范围

标准 $k$–$\varepsilon$ 模型适用于充分发展的高雷诺数湍流，不宜直接积分到黏性底层。采用壁面函数时，第一层单元中心布置在对数区：

$$
U^+=\frac{U_t}{u_\tau}
=\frac1\kappa\ln(Ey^+),
\qquad
y^+=\frac{\rho u_\tau y_P}{\mu},
\tag{5.41}
$$

其中 $U_t$ 为平行壁面的速度，$u_\tau=\sqrt{\tau_w/\rho}$ 为摩擦速度。可用 $u_\tau=C_\mu^{1/4}\sqrt{k}$ 估算近壁湍流尺度，近壁耗散率常给为

$$
\varepsilon_P=\frac{C_\mu^{3/4}k_P^{3/2}}{\kappa y_P}.
\tag{5.42}
$$

标准模型稳健、成本低，在自由剪切流和许多工程流动中表现良好，但也存在明显限制：

- 近壁低雷诺数区域需要壁面函数或专门修正；
- 对强逆压梯度、分离、回流和曲率影响的预测有限；
- 各向同性涡黏假设难以描述复杂湍流应力；
- 在部分强梯度区域可能高估涡黏和扩散。

这些限制促使 $k$–$\omega$、SST、雷诺应力模型以及 LES 等方法的发展。

## 3.4 $k$–$\omega$ 与 SST 湍流模型

### 3.4.1 比耗散率与 Wilcox $k$–$\omega$ 模型

$k$–$\omega$ 模型以比耗散率 $\omega$ 替代 $\varepsilon$。两者的常用关系为

$$
\varepsilon=\beta^*k\omega,
\qquad
\mu_t=\rho\frac{k}{\omega},
\qquad
\ell\sim\frac{\sqrt k}{\omega}.
\tag{5.43}
$$

一种便于说明模型结构的守恒形式为

$$
\frac{\partial\rho k}{\partial t}
+\frac{\partial\rho U_jk}{\partial x_j}
=P_k-\beta^*\rho k\omega
+\frac{\partial}{\partial x_j}
\left[(\mu+\sigma_k\mu_t)\frac{\partial k}{\partial x_j}\right],
\tag{5.44}
$$

$$
\frac{\partial\rho\omega}{\partial t}
+\frac{\partial\rho U_j\omega}{\partial x_j}
=\frac{\gamma}{\nu_t}P_k-\beta\rho\omega^2
+\frac{\partial}{\partial x_j}
\left[(\mu+\sigma_\omega\mu_t)\frac{\partial\omega}{\partial x_j}\right]
+D_\omega ,
\tag{5.45}
$$

其中 $\nu_t=\mu_t/\rho$，$D_\omega$ 表示具体版本中的交叉扩散项。Wilcox 模型可直接积分到壁面附近，对边界层和逆压梯度通常比标准 $k$–$\varepsilon$ 更合适；其不足是对自由流 $\omega$ 边界值较敏感。

固壁处 $k=0$，$\omega$ 采用与第一层网格距离相适应的壁面值。进口和自由流中的 $k$、$\omega$ 不应随意置零，否则会产生过大涡黏或奇异尺度。模型验证时，壁面第一层网格和远场条件必须与所采用的模型版本一致。

### 3.4.2 Menter BSL 与 SST 模型

Menter BSL/SST 模型利用混合函数，在近壁区域采用 $k$–$\omega$ 形式，在远离壁面区域逐渐转向转换后的 $k$–$\varepsilon$ 形式。模型常数采用

$$
\phi=F_1\phi_1+(1-F_1)\phi_2 .
\tag{5.46}
$$

将 $k$–$\varepsilon$ 方程通过 $\varepsilon=\beta^*k\omega$ 转换为 $\omega$ 方程时，会出现交叉扩散项

$$
D_\omega=2(1-F_1)\rho\sigma_{\omega2}
\frac1\omega
\frac{\partial k}{\partial x_j}
\frac{\partial\omega}{\partial x_j}.
\tag{5.47}
$$

令 $d$ 为到壁面的距离，定义

$$
CD_{k\omega}=\max\left(
2\rho\sigma_{\omega2}\frac1\omega
\frac{\partial k}{\partial x_j}
\frac{\partial\omega}{\partial x_j},
\varepsilon_{CD}\right),
\tag{5.48}
$$

其中 $\varepsilon_{CD}$ 为防止除零的小正数。混合函数可写为

$$
F_1=\tanh(\arg_1^4),\qquad
F_2=\tanh(\arg_2^2),
\tag{5.49}
$$

$$
\arg_1=\min\left\{
\max\left[\frac{\sqrt k}{\beta^*\omega d},
\frac{500\nu}{d^2\omega}\right],
\frac{4\rho\sigma_{\omega2}k}{CD_{k\omega}d^2}
\right\},
\qquad
\arg_2=\max\left[\frac{2\sqrt k}{\beta^*\omega d},
\frac{500\nu}{d^2\omega}\right].
\tag{5.50}
$$

SST 还限制涡黏，以改善剪切层中的输运行为：

$$
\mu_t=\frac{\rho a_1k}
{\max(a_1\omega,\Omega F_2)},
\tag{5.51}
$$

其中 $\Omega$ 为涡量不变量，常取 $a_1=0.31$。常见参数包括 $\beta^*=0.09$、$\kappa=0.41$、$\sigma_{k1}=0.85$、$\sigma_{\omega1}=0.5$、$\beta_1=0.075$、$\sigma_{k2}=1.0$、$\sigma_{\omega2}=0.856$、$\beta_2=0.0828$。系数应按所采用的原始模型版本完整配套使用，不宜混用不同版本的定义。

本项目实现 Menter 等人 2003 年提出的 SST-2003 版本。该版本在式（5.51）中以应变率不变量 $S$ 代替涡量 $\Omega$，并在 $k$ 和 $\omega$ 两个方程中均采用限制生成项

$$
\widetilde P_k=\min(P_k,10\beta^*\rho k\omega).
$$

相应的生成项系数为 $\gamma_1=5/9$、$\gamma_2=0.44$；近壁无滑移壁面在单元中心有限体积法中采用 $k_w=0$ 与低雷诺数解析边界条件 $\omega_w=6\nu/(\beta_1\delta_w^2)$（其中 $\delta_w$ 为第一层单元中心到壁面的法向距离），负交叉扩散项按 Patankar 保正线性化处理以增强对角占优性，并在可压缩流动中计入膨胀修正生成项 $-\frac23\rho k(\nabla\cdot\mathbf U)$ 及动量方程中的各向同性雷诺应力梯度 $-\nabla(\frac23\rho k)$。采用原始 SST 的涡量形式时，应明确标注为另一模型变体，不能与 SST-2003 的常数及限制器混称。

SST 兼具近壁积分和自由流稳健性，通常比标准 $k$–$\varepsilon$ 更适合逆压梯度和分离流，但它仍是基于涡黏假设的 RANS 模型，不能保证准确预测所有分离、转捩和强各向异性流动。需说明的是，第3.5节的大涡模拟（LES）与第3.6.4节的四方程传热模型作为湍流与湍流传热的理论延伸列出，当前二维求解器代码实现了层流、标准 $k$–$\varepsilon$（配对数壁面函数）及 SST-2003 $k$–$\omega$ 三类模型。

### 3.4.3 典型 RANS 湍流算例描述与结果分析

为定量检验第3.3节标准 $k$–$\varepsilon$（对数壁面函数）与第3.4节 Menter SST-2003（低 $y^+$ 近壁积分）两种湍流模型，本项目通过 `make validate-turbulence` 在外流边界层与内流强曲率弯管两类标准基准上完成了 12 组三层级网格敏感性验证（数据记录于 `validation/metrics.csv`）。全部算例在收敛后**零单元触及涡黏比上限**，且单元质量不平衡与净边界通量均达到 $10^{-16}\text{–}10^{-14}$ 机器舍入量级。

#### 1. NASA 2DZPG 零压力梯度平板湍流边界层（`plate_k_epsilon` 与 `plate_sst_k_omega`）

- **算例描述**：参照 NASA 湍流模型验证资源库（TMR）2DZPG 构型，计算域水平跨度 $x\in[-0.33,2.0]\ \mathrm{m}$、高度 $y\in[0,1.0]\ \mathrm{m}$；$x\in[-0.33,0]$ 为对称滑移前导段，$x\in[0,2.0]$ 为无滑移平板，上边界为滑移远场，出口 $p=0$。来流 $\rho=1.0\ \mathrm{kg/m^3}$、$U_\infty=1.0\ \mathrm{m/s}$、$\mu=2.0\times10^{-7}\ \mathrm{Pa\cdot s}$，对应单位长度雷诺数 $Re_{x=1}=5\times10^6$。设计粗（4,500 单元）、中（9,380 单元）、细（20,000 单元）三套法向拉伸结构化四边形网格：标准 $k$–$\varepsilon$ 将首层单元中心置于对数律区（$y^+\in[26.2,89.8]$），SST-2003 则加密近壁网格至黏性底层（$y^+\in[0.44,2.34]$）。对比基准为 NASA 公布的 Kármán–Schoenherr 摩阻关联 $C_f(Re_\theta)$（$4000<Re_\theta<13000$）与 $Re_\theta=10000$ 处的 Coles 速度剖面 $u^+(y^+)$。
- **结果与分析**：三套网格的定量误差列于下表，摩阻与速度剖面对比见图5.1与图5.2。

| 湍流模型 | 网格层级（单元数） | 迭代步数 | 平板 $y^+$ 范围 | $C_f$ 相对 RMSE | $u^+$ 相对 RMSE | 阻力系数 $C_D$ | 质量不平衡 |
|---|---|---:|---:|---:|---:|---:|---:|
| 标准 $k$–$\varepsilon$ | 粗（4,500） | 461 | 69.78–89.94 | 6.86% | 1.69% | 0.002881 | $1.64\times10^{-15}$ |
| 标准 $k$–$\varepsilon$ | 中（9,380） | 748 | 43.59–54.91 | 6.85% | 1.88% | 0.002882 | $6.27\times10^{-16}$ |
| 标准 $k$–$\varepsilon$ | 细（20,000） | 1,311 | 26.16–33.01 | 6.82% | 2.05% | 0.002882 | $1.14\times10^{-15}$ |
| SST-2003 $k$–$\omega$ | 粗（4,500） | 821 | 1.81–2.34 | 3.47% | 7.36% | 0.003172 | $8.34\times10^{-16}$ |
| SST-2003 $k$–$\omega$ | 中（9,380） | 3,533 | 0.88–1.11 | 4.48% | 2.52% | 0.002960 | $2.48\times10^{-16}$ |
| SST-2003 $k$–$\omega$ | 细（20,000） | 2,734 | 0.44–0.55 | 6.32% | 1.43% | 0.002898 | $1.51\times10^{-15}$ |

从表与图中可观察到两个典型的湍流近壁离散规律：第一，标准 $k$–$\varepsilon$ 在对数律壁面函数有效区间（$y^+\approx 30\text{–}90$）内表现出极强的网格不敏感性，三套网格的 $C_D$ 稳定在 $0.002882$、$C_f$ 相对 RMSE 稳定在 $6.8\%$ 左右、$u^+$ RMSE 约 $1.7\%\text{–}2.1\%$；第二，采用直接近壁积分的 SST-2003 模型对第一层网格 $y^+$ 极为敏感——当 $y^+$ 由粗网格的 $1.8\text{–}2.3$ 加密至细网格的 $0.44\text{–}0.55$ 时，黏性底层与缓冲层速度梯度被充分解析，$u^+$ 剖面相对 RMSE 由 $7.36\%$ 显著下降至 **$1.43\%$**，且细网格积分阻力系数 $C_D=0.002898$ 与 $k$–$\varepsilon$ 结果高度一致（偏差约 $0.6\%$）。需要说明的是，SST 的 $C_f$ 相对 RMSE 随加密由 $3.5\%$ 升至 $6.3\%$：粗网格的较小数值是壁面层欠分辨与模型偏差部分抵消的结果，不应解读为粗网格更准；以 $u^+$ 剖面和 $C_D$ 的收敛趋势为判断依据更合适。三个 SST 平板层级以及 SST 弯管均采用 `pressure_gradient = gauss`（第3.2.9节）——SST 中等网格（弯管与平板）在最小二乘压力梯度下无法满足收敛容差（弯管的湍流残差停在约 $4\times10^{-6}$，容差为 $2\times10^{-6}$）；关闭 Majumdar 修正或改用 Green–Gauss 压力梯度均可恢复收敛，本项目取后者，三个层级随之统一。

![零压力梯度平板壁面摩阻系数 Cf 与 Kármán-Schoenherr 参考解对比](../validation/figures/plate_cf_comparison.svg)

**图5.1** 零压力梯度平板（$Re_{x=1}=5\times10^6$）标准 $k$–$\varepsilon$ 与 SST-2003 模型计算的壁面摩阻系数 $C_f(Re_\theta)$ 与 Kármán–Schoenherr 理论关联对比（所有网格均满足 $C_f$ RMSE $<7\%$ 且零单元触及涡黏上限）。

![零压力梯度平板速度剖面 u+ 与 Coles 律对比](../validation/figures/plate_uplus_comparison.svg)

**图5.2** 平板 $Re_\theta=10000$ 处近壁无量纲速度剖面 $u^+(y^+)$ 与 Coles 参考律对比（细网格 SST 在 $y^+\approx0.44\text{–}0.55$ 处直接积分至壁面，$u^+$ RMSE 降至 $1.43\%$）。

#### 2. Enayet 90° 平面弯管湍流内流（`elbow_k_epsilon` 与 `elbow_sst_k_omega`）

- **算例描述**：参照 Enayet 等人（1982）的 90° 弯管实验（Ansys VMFL030 基准），平面弯管宽 $D=1.0\ \mathrm{m}$、中心线曲率半径 $R_c/D=2.8$，包含 $5D$ 入口直段、$90^\circ$ 弯曲段和 $10D$ 出口直段。入口速度 $U_b=1.0\ \mathrm{m/s}$、$\rho=1.0\ \mathrm{kg/m^3}$、$\mu=1/43000\ \mathrm{Pa\cdot s}$（$Re_D=43000$），入口湍流强度 $I=5\%$、积分长度尺度 $\ell=0.07D$（$k_{\mathrm{in}}=0.00375$、$\varepsilon_{\mathrm{in}}=5.394\times10^{-4}$）；上下弯壁无滑移，出口 $p=0$。采用粗（3,960）、中（8,500）、细（16,800）三套双侧近壁拉伸网格，对比弯管 $75^\circ$ 截面径向速度分布（$y/d=0$ 为内弯壁，$y/d=1$ 为外弯壁）。
- **结果与分析**：定量汇总如下表，75° 截面对比见图5.3。

| 湍流模型 | 网格层级（单元数） | 迭代步数 | $y^+$ 范围 | 75° 截面 RMSE | 75° 截面最小流速 | 总压降 $\Delta p$ | 压损系数 $K_L$ | 质量不平衡 |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 标准 $k$–$\varepsilon$ | 粗（3,960） | 756 | 23.01–37.49 | 17.75% | 0.617 | 0.1154 | 0.2307 | $9.95\times10^{-15}$ |
| 标准 $k$–$\varepsilon$ | 中（8,500） | 1,302 | 16.63–27.68 | 17.92% | 0.622 | 0.1159 | 0.2317 | $3.22\times10^{-15}$ |
| 标准 $k$–$\varepsilon$ | 细（16,800） | 2,285 | 11.89–20.74 | 18.07% | 0.587 | 0.1158 | 0.2316 | $9.84\times10^{-16}$ |
| SST-2003 $k$–$\omega$ | 粗（3,960） | 530 | 1.43–4.03 | 17.42% | 0.143 | 0.1379 | 0.2758 | $7.85\times10^{-15}$ |
| SST-2003 $k$–$\omega$ | 中（8,500） | 832 | 0.66–2.26 | 17.54% | 0.297 | 0.1238 | 0.2476 | $2.91\times10^{-15}$ |
| SST-2003 $k$–$\omega$ | 细（16,800） | 1,215 | 0.32–1.25 | 17.84% | 0.196 | 0.1195 | 0.2389 | $8.29\times10^{-15}$ |

物理上，流经 90° 弯道时离心力在径向建立“外高内低”的压力梯度，促使主流偏向内侧加速、外侧减速；至 $75^\circ$ 附近内壁面出现逆压梯度，SST-2003 由于剪应力输运限制（式 5.51）预测出明显更强的近内壁减速（最小流速 $0.196$ vs 标准 $k$–$\varepsilon$ 的 $0.587$）。数值实现上，细网格 SST 在 $\omega$ 方程生成项中采用解析约简 $\widetilde P_k/\mu_t=\min(\max(S^2-\frac23(\nabla\cdot\mathbf U)^2-\frac23\omega_{\mathrm{eff}}\nabla\cdot\mathbf U,0),10\beta^*\omega\omega_{\mathrm{eff}})$ 消除极小 $k$ 区域的 $0/0$ 奇性，并配合 `venkatakrishnan` 光滑限制器，在 $1215$ 步内稳定收敛至机器级质量守恒（$8.29\times10^{-15}$）。值得注意的是，两类模型在 75° 截面的相对 RMSE 均稳定在约 $17.4\%\text{–}18.1\%$ 且不随网格加密而消失——这并非离散误差，而是**二维平面模型无法刻画三维圆管弯道中一对反向旋转的 Dean 二次流涡**所导致的模型维度差异，这也直观印证了第2.12.4节关于区分“离散误差”与“物理模型误差”的重要原则。

![90度弯管75度截面速度分布与Enayet实验对比](../validation/figures/elbow_75deg_comparison.svg)

**图5.3** 90° 平面弯管（$Re_D=43000$）75° 截面流速分布与 Enayet 等人实验数据对比（两类 RANS 模型均再现内弯加速—外弯减速趋势，二维近似下约 $17.4\%\text{–}18.1\%$ 的 RMSE 主要源于三维圆管 Dean 二次流缺失）。

## 3.5 大涡模拟

### 3.5.1 RANS 的不足与 LES 的基本思想

RANS 对所有湍流尺度的影响进行统计建模，适合许多稳态工程计算，但在以下问题中可能不足：

- 需要瞬时涡结构、湍流噪声和非定常载荷；
- 大尺度分离、涡脱落、旋转流和强二次流；
- 混合层、射流和尾迹的发展对涡黏耗散过于敏感；
- 需要区分大尺度相干运动与随机小尺度脉动。

LES 直接求解网格能够分辨的大尺度运动，只对亚格子尺度建模。由于更小尺度的湍流更接近各向同性，亚格子模型通常比全谱 RANS 模型承担较少的物理描述任务，但 LES 必须采用足够细的三维网格和时间分辨率。

### 3.5.2 空间滤波与滤波方程

瞬时变量分解为滤波量与亚格子量：

$$
f=\overline f+f'.
\tag{5.52}
$$

物理空间滤波定义为

$$
\overline f(\mathbf x,t)=
\int_\Omega G(\mathbf x-\mathbf x';\Delta)
f(\mathbf x',t)\,\mathrm d\mathbf x',
\qquad
\int_\Omega G(\mathbf x;\Delta)\,\mathrm d\mathbf x=1.
\tag{5.53}
$$

盒式滤波器计算简单，常与有限体积网格结合；高斯滤波器具有较光滑的谱响应；截断 Fourier 滤波器在谱方法中常用。有限体积离散的网格本身也起到一定滤波作用。

与雷诺平均不同，空间滤波一般不满足“再次滤波不变”，也不一定与空间微分交换顺序。在交换误差可忽略或可作一致处理的条件下，不可压缩滤波方程为

$$
\frac{\partial\overline u_i}{\partial x_i}=0,
\tag{5.54}
$$

$$
\rho\left(
\frac{\partial\overline u_i}{\partial t}
+\frac{\partial\overline u_i\overline u_j}{\partial x_j}
\right)
=-\frac{\partial\overline p}{\partial x_i}
+\mu\frac{\partial^2\overline u_i}{\partial x_j\partial x_j}
-\frac{\partial\tau_{ij}^{sgs}}{\partial x_j},
\tag{5.55}
$$

其中亚格子应力为

$$
\tau_{ij}^{sgs}
=\rho\left(\overline{u_iu_j}-\overline u_i\overline u_j\right).
\tag{5.56}
$$

该未知项需要亚格子封闭模型。

### 3.5.3 Smagorinsky 与动态模型

亚格子涡黏模型采用

$$
\left(\tau_{ij}^{sgs}\right)^d
=\tau_{ij}^{sgs}-\frac13\tau_{kk}^{sgs}\delta_{ij}
=-2\mu_t\overline S_{ij},
\tag{5.57}
$$

其中 $\overline S_{ij}$ 为可解尺度应变率。Smagorinsky 模型给出

$$
\mu_t=\rho L_s^2|\overline S|,
\qquad
L_s=C_s\Delta,
\qquad
|\overline S|=\sqrt{2\overline S_{ij}\overline S_{ij}},
\qquad
\Delta\approx V^{1/3}.
\tag{5.58}
$$

理论估计 $C_s$ 约为0.18，工程中常取0.1–0.2。固定系数模型在近壁区域可能产生过大耗散，可使用

$$
L_s=\min(\kappa d,C_s\Delta)
\tag{5.59}
$$

或近壁阻尼函数。

动态 Smagorinsky 模型利用两种滤波尺度及 Germano 恒等式，根据局部流场动态确定系数。一种常用投影形式为

$$
C_s^2\approx
\frac{\langle L_{ij}M_{ij}\rangle}
{\langle M_{kl}M_{kl}\rangle},
\tag{5.60}
$$

其中 $L_{ij}$ 为两种尺度之间的可解析应力，$M_{ij}$ 为相应的模型张量，尖括号表示必要的局部或统计平均。动态过程还需处理分母过小和负系数等数值问题。

### 3.5.4 WALE 模型

WALE（Wall-Adapting Local Eddy-Viscosity）模型同时利用应变率和旋转信息，使涡黏在壁面附近自然衰减。定义速度梯度 $g_{ij}=\partial\overline u_i/\partial x_j$ 及

$$
s_{ij}^d=\frac12(g_{ik}g_{kj}+g_{jk}g_{ki})
-\frac13\delta_{ij}g_{kl}g_{lk}.
\tag{5.61}
$$

其涡黏可写为

$$
\mu_t=\rho L_s^2
\frac{(s_{ij}^ds_{ij}^d)^{3/2}}
{(\overline S_{ij}\overline S_{ij})^{5/2}
+(s_{ij}^ds_{ij}^d)^{5/4}},
\qquad
L_s=\min(C_w\Delta,\kappa d).
\tag{5.62}
$$

WALE 不需要额外的传统壁面函数即可获得合理的近壁衰减，适合壁湍流、旋转流和分离流 LES，但计算形式比 Smagorinsky 模型复杂。

LES 的结果验证不能只展示瞬时云图，还应检查网格滤波尺度、时间步、采样时间、平均量和二阶统计量。若网格和时间分辨率不足，再复杂的亚格子模型也无法弥补未解析的大尺度运动。

## 3.6 能量方程与湍流传热

### 3.6.1 焓形式与温度形式

低速、忽略压力功和黏性耗散等附加项时，焓形式的能量方程可写为

$$
\frac{\partial\rho h}{\partial t}
+\nabla\cdot(\rho\mathbf Uh)
=\nabla\cdot(k_f\nabla T)+q_T,
\tag{5.63}
$$

其中 $h$ 为比焓，$k_f$ 为导热系数，$q_T$ 为体积热源。若 $dh=c_p\,\mathrm dT$ 且 $c_p$ 为常数，可写为

$$
\rho c_p\left(\frac{\partial T}{\partial t}
+\mathbf U\cdot\nabla T\right)
=\nabla\cdot(k_f\nabla T)+q_T.
\tag{5.64}
$$

在常 $c_p$ 条件下，还可整理成第2章的通用温度输运形式：

$$
\frac{\partial\rho T}{\partial t}
+\nabla\cdot(\rho\mathbf UT)
=\nabla\cdot\left(\frac{k_f}{c_p}\nabla T\right)
+\frac{q_T}{c_p}.
\tag{5.65}
$$

选择总能量、总焓、内能、焓或温度作为求解变量，取决于可压缩性、状态方程和边界条件。变量形式改变时，源项和扩散系数也必须一致转换，不能只替换未知量符号。

### 3.6.2 有限体积离散与热边界条件

能量方程可直接采用通用对流—扩散离散：

$$
a_PT_P=\sum_{NB}a_{NB}T_{NB}+b_P.
\tag{5.66}
$$

界面质量流量应使用压力—速度耦合后满足离散连续性的流量，导热系数界面插值和热物性更新则按第2章处理。非线性辐射、相变或变物性源项可进行局部线性化。

设壁面热流 $q_w$ 以进入流体单元为正，典型边界包括：

- **给定壁温**：$T_w=T_s$，界面法向温度梯度由 $T_P$、$T_w$ 和中心到壁面的距离近似；
- **给定热流**：直接给定 $q_w=q_0$，加入能量方程右端；
- **对流传热边界**：

$$
q_w=h_{\mathrm{conv}}(T_w-T_P),
\tag{5.67}
$$

其中 $h_{\mathrm{conv}}$ 为壁面与流体之间的对流传热系数（当壁温高于近壁流体温度 $T_w>T_P$ 时，热量进入流体，$q_w>0$）。采用湍流壁面函数时，热壁面函数必须与速度壁面处理和第一层网格位置相容。

### 3.6.3 雷诺平均能量方程与 SGDH

对能量方程进行雷诺平均后，会出现湍流热通量 $-\rho\overline{\mathbf U'h'}$。简单梯度扩散假设（SGDH）将其写为

$$
-\rho\overline{u_i'h'}=\lambda_t\frac{\partial T}{\partial x_i},
\qquad
\lambda_t=\frac{\mu_tc_p}{Pr_t},
\tag{5.68}
$$

其中 $Pr_t$ 为湍流普朗特数。于是平均能量方程中的有效导热系数为

$$
k_{\mathrm{eff}}=k_f+\lambda_t.
\tag{5.69}
$$

普通空气和水的许多工程计算常分别取 $Pr_t\approx0.9$ 和 $Pr_t\approx1.0$，但它并不是普适常数。SGDH 假定热通量方向与温度梯度方向相反，并通过标量涡黏建立动量与热量输运的比拟。

### 3.6.4 低、高及变 $Pr$ 数传热

分子普朗特数为

$$
Pr=\frac{\nu}{\alpha}
=\frac{\mu c_p}{k_f},
\qquad Pe=Pr\,Re.
\tag{5.70}
$$

液态金属具有很低的 $Pr$，例如钠和铅铋合金可分别处于0.01附近和0.02附近；超临界水和超临界 CO$_2$ 在拟临界区域的物性及 $Pr$ 会显著变化。此时动量与热量边界层不再具有简单相似性，固定 $Pr_t$ 的 SGDH 可能产生明显误差。

湍流热通量封闭可分为以下层级：

| 方法 | 基本处理 | 特点与限制 |
|---|---|---|
| 变 $Pr_t$ 的 SGDH | 用 $Pr_t=f(Pr,Pe)$ 等经验关系 | 实现简单，但依赖工质、几何和工况 |
| 代数热通量模型 AHFM | 直接建立 $\overline{u_i'T'}$ 的代数关系 | 可描述非梯度和各向异性输运，形式更复杂 |
| 微分热通量模型 DHFM | 求解 $\overline{u_i'T'}$ 的输运方程 | 物理内容丰富，方程和封闭项更多 |
| 四方程模型 | 求解 $k$、$\varepsilon$、$k_\theta$、$\varepsilon_\theta$ | 通过热时间尺度计算湍流热扩散，不依赖固定 $Pr_t$ |
| 机器学习模型 | 用数据拟合热通量或模型系数 | 依赖训练数据覆盖范围和物理约束 |

四方程模型引入温度脉动强度及其耗散率，常用定义为 $k_\theta=\tfrac12\overline{T'^2}$。其典型方程结构为

$$
\frac{\partial k_\theta}{\partial t}
+U_i\frac{\partial k_\theta}{\partial x_i}
=\frac{\partial}{\partial x_i}
\left[\left(\alpha+\frac{\alpha_t}{\sigma_{k\theta}}\right)
\frac{\partial k_\theta}{\partial x_i}\right]
+P_\theta-\varepsilon_\theta,
\tag{5.71}
$$

$$
\frac{\partial\varepsilon_\theta}{\partial t}
+U_i\frac{\partial\varepsilon_\theta}{\partial x_i}
=\frac{\partial}{\partial x_i}
\left[\left(\alpha+\frac{\alpha_t}{\sigma_{\varepsilon\theta}}\right)
\frac{\partial\varepsilon_\theta}{\partial x_i}\right]
+\frac{\varepsilon_\theta}{k_\theta}(C_{P1}P_\theta-C_{D1}\varepsilon_\theta)
+\frac{\varepsilon_\theta}{k}(C_{P2}P_k-C_{D2}\varepsilon).
\tag{5.72}
$$

湍流热扩散率通过局部热时间尺度计算：

$$
\overline{u_i'T'}=-\alpha_t\frac{\partial T}{\partial x_i},
\qquad
\alpha_t=C_\theta k\tau_l^\theta,
\qquad
\tau_l^\theta=\tau_l^\theta(k,\varepsilon,k_\theta,\varepsilon_\theta,Pr).
\tag{5.73}
$$

不同四方程和代数模型的时间尺度及常数定义并不完全相同，实现时应完整采用同一模型的方程组。低 $Pr$ 铅铋后台阶等算例表明，先进热通量模型可显著改善温度场和 Nu 数预测；但在分子扩散影响很小、强对流占主导的情况下，不同模型的差别可能减弱。

## 3.7 热膨胀与可压缩流动

### 3.7.1 热膨胀流体与低速模型

当密度随温度显著变化时，不能再把 $\rho$ 视为常数。热膨胀低速模型采用

$$
\rho=\rho(T)
\tag{5.74}
$$

并联合连续性、动量和能量方程。将连续性方程展开，有

$$
\nabla\cdot\mathbf U
=-\frac1\rho\left(\frac{\partial\rho}{\partial t}
+\mathbf U\cdot\nabla\rho\right)
=-\frac1\rho\frac{\mathrm D\rho}{\mathrm Dt}
=-\frac1\rho\frac{\mathrm d\rho}{\mathrm dT}
\frac{\mathrm DT}{\mathrm Dt}.
\tag{5.75}
$$

因此，速度散度不再为零，而由温度变化引起。低速求解时可将密度物质导数作为源项处理，用上一时间步或当前外迭代的温度场估计，再在能量方程更新后重新计算密度。整体仍可沿用不可压缩压力修正框架，但连续性残差必须包含密度变化。

### 3.7.2 Boussinesq 近似

若密度变化很小，可只在浮力项中保留密度变化，其余位置使用参考密度 $\rho_0$。线性热膨胀关系为

$$
\rho=\rho_0[1-\beta(T-T_0)],
\qquad
\beta=-\frac1{\rho_0}\left(\frac{\partial\rho}{\partial T}\right)_p,
\qquad
\beta|T-T_0|\ll1.
\tag{5.76}
$$

除密度外，其余物性也近似为常数。定义静水修正压力

$$
p_{rgh}=p-\rho_0\mathbf g\cdot\mathbf x,
\tag{5.77}
$$

Boussinesq 控制方程写为

$$
\nabla\cdot\mathbf U=0,
\tag{5.78}
$$

$$
\rho_0\frac{\mathrm D\mathbf U}{\mathrm Dt}
=-\nabla p_{rgh}-\rho_0\beta(T-T_0)\mathbf g
+\mu\nabla^2\mathbf U,
\tag{5.79}
$$

$$
\rho_0c_p\frac{\mathrm DT}{\mathrm Dt}
=\nabla\cdot(k_f\nabla T)+S_q.
\tag{5.80}
$$

与常密度方程相比，主要差别是增加了浮力源项。热流体通常因密度降低而产生与重力相反的浮力，从而驱动自然对流。Boussinesq 近似不适合大温差、强变物性或显著可压缩效应问题。

**验证算例：de Vahl Davis 差分加热方腔自然对流（`boussinesq_coarse` / `medium` / `fine`）**

- **算例描述**：封闭单位正方形腔 $\Omega=[0,1]\times[0,1]\ \mathrm{m}^2$，四壁均无滑移；左壁恒高温 $T_h=301\ \mathrm{K}$，右壁恒低温 $T_c=300\ \mathrm{K}$，上下壁绝热。重力竖直向下，参数取 $\rho_0=1.0\ \mathrm{kg/m^3}$、$\mu=0.71\ \mathrm{Pa\cdot s}$、$k_f=1.0\ \mathrm{W/(m\cdot K)}$、$c_p=1.0\ \mathrm{J/(kg\cdot K)}$、$\beta=10^{-3}\ \mathrm{K}^{-1}$、$T_0=300.5\ \mathrm{K}$、$g=-7.1\times10^6\ \mathrm{m/s^2}$，使热扩散率 $\alpha=k_f/(\rho_0 c_p)=1.0$，对应标准无量纲参数 $Pr=0.71$、$Ra=g\beta\Delta T L^3/(\nu\alpha)=10^4$，且输出速度直接等于基准定义的无量纲扩散尺度速度。采用 $16\times16$、$24\times24$、$32\times32$ 三套均匀四边形网格与无限制二阶迎风格式求解，对照 de Vahl Davis（1983）基准值：热壁面平均努塞尔数 $\overline{Nu}=2.243$、竖直中线最大水平速度 $u_{\max}=16.178$、水平中线最大竖直速度 $v_{\max}=19.617$。
- **结果与分析**：定量网格收敛结果如下表及图5.4所示。

| 网格层级 | 单元数 | 迭代步数 | 热壁面 $\overline{Nu}$ | $\overline{Nu}$ 相对误差 | $u_{\max}$ | $u_{\max}$ 误差 | $v_{\max}$ | $v_{\max}$ 误差 | 质量不平衡 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `16 × 16` | 256 | 313 | 2.3213 | 3.491% | 16.158 | 0.127% | 19.284 | 1.700% | $6.38\times10^{-16}$ |
| `24 × 24` | 576 | 619 | 2.2786 | 1.586% | 16.155 | 0.143% | 19.476 | 0.721% | $2.22\times10^{-16}$ |
| `32 × 32` | 1,024 | 1,018 | 2.2637 | 0.924% | 16.190 | 0.073% | 19.555 | 0.317% | $2.83\times10^{-16}$ |

左侧热流体受浮力抬升、右侧冷流体下沉，在方腔内形成对称的顺时针单涡环流；随网格从 $16\times16$ 加密至 $32\times32$，$\overline{Nu}$ 误差单调降至 **$0.924\%$**，$u_{\max}$ 与 $v_{\max}$ 误差分别低至 **$0.073\%$** 与 **$0.317\%$**，且最大单元质量不平衡始终保持在 $10^{-16}$ 量级。这联合验证了 Boussinesq 浮力体积分（式 5.93a）、温度—动量双向耦合以及近壁导热通量后处理的正确性。

![de Vahl Davis 自然对流方腔 Nusselt 数网格收敛曲线](../validation/figures/boussinesq_nusselt_grid.svg)

**图5.4** Boussinesq 自然对流方腔（$Ra=10^4,Pr=0.71$）平均 Nusselt 数随网格加密的收敛历程（$32\times32$ 细网格误差降至 $0.924\%$）。

**流场与温度场的等值线分析。** 图5.4a 给出 $32\times32$ 网格的温度、流函数以及两个速度分量的等值线（温度取 $\theta=(T-T_c)/(T_h-T_c)$，间隔 $0.05$；流函数按 $u=\partial\psi/\partial y$ 由 $u$ 沿 $y$ 积分得到，红线分别为 $\theta=0.5$、$u=0$、$v=0$ 零等值线）。

1. **温度场。** 热、冷壁面附近等温线密集，形成薄的热边界层；腔体核心区的等温线接近水平，说明核心流体呈稳定的温度分层，核心温度梯度远小于纯导热的 $|\partial\theta/\partial x|=1$。$Ra=10^4$ 时对流已显著改变温度场：图5.4b 右图中，水平中线上的温度并不是导热解的直线，而是在 $0.4\lesssim x\lesssim0.6$ 出现近似平台（$\theta\approx0.5$）。$\theta=0.5$ 的等值线过方腔中心，中心温度为 $\theta=0.5000000$，与自然对流问题的中心对称性 $\theta(x,y)+\theta(1-x,1-y)=1$ 一致，这是数值解未引入对称破缺的间接检验。
2. **流函数与速度。** 流线是一族闭合的、近似同心的椭圆，沿顺时针方向环绕，流函数极值 $\psi_{\min}=-5.081$ 出现在 $(x,y)\approx(0.52,0.48)$，即涡心几乎位于腔体中心，没有高 $Ra$ 时的涡心偏移或二次涡。$u$ 等值线有上下两个极值区：上部（$y\approx0.83$）向右、下部（$y\approx0.17$）向左，$u=0$ 的红线位于腔体中部；$v$ 等值线的两个极值区位于热壁（$x\approx0.11$，向上）和冷壁（$x\approx0.89$，向下）近旁，$v=0$ 的红线靠近 $x=0.5$。这些极值区全部落在壁面边界层内。
3. **与基准值的对比。** 图5.4b 比较三套网格的竖直、水平中线速度。三条曲线几乎重合，最大值随网格加密收敛到基准值：$u_{\max}=16.158$、$16.155$、$16.190$（基准 $16.178$），位置 $y=0.844$、$0.813$、$0.828$；$v_{\max}=19.284$、$19.476$、$19.555$（基准 $19.617$），位置 $x=0.094$、$0.104$、$0.109$。极值位置的离散只有半个网格尺度，与单元中心取样一致。
4. **壁面传热分布。** 热壁局部 $Nu$ 沿壁面很不均匀：在壁面下部（$y\approx0.14$）冷流体刚撞击热壁，热边界层最薄，局部 $Nu$ 约为 $3.6$（三套网格由粗到细 $3.90$、$3.68$、$3.61$ 单调下降）；沿上升流动方向边界层增厚，到壁面顶部（$y\approx0.98$）局部 $Nu$ 降至约 $0.58$。平均值 $\overline{Nu}=2.2637$ 即是这条分布的积分，所以 $\overline{Nu}$ 对壁面下部边界层起始区的分辨率最敏感，这与粗网格 $\overline{Nu}$ 误差（$3.49\%$）明显大于 $u_{\max}$ 误差（$0.13\%$）的现象相符。

![de Vahl Davis 方腔温度、流函数与速度等值线](../validation/figures/boussinesq_cavity_contours.svg)

**图5.4a** $Ra=10^4$、$Pr=0.71$、$32\times32$ 网格下方腔内的温度、流函数、水平速度和竖直速度等值线。

![de Vahl Davis 方腔中线速度与中线温度](../validation/figures/boussinesq_cavity_centerlines.svg)

**图5.4b** 三套网格的竖直中线 $u$、水平中线 $v$ 与水平中线 $\theta$（红色虚线为基准的 $u_{\max}$、$v_{\max}$，点线为纯导热解）。图由 `python3 cases/plot_thermal_contours.py` 根据 `cases/boussinesq_cavity/*/results/*.plt` 生成。

### 3.7.3 可压缩控制方程

可压缩流动必须联立质量、动量、能量和状态方程：

$$
\frac{\partial\rho}{\partial t}
+\nabla\cdot(\rho\mathbf U)=0,
\tag{5.81}
$$

$$
\frac{\partial\rho\mathbf U}{\partial t}
+\nabla\cdot(\rho\mathbf U\otimes\mathbf U)
=-\nabla p+\nabla\cdot\boldsymbol\tau+\rho\mathbf g,
\tag{5.82}
$$

$$
\frac{\partial\rho E}{\partial t}
+\nabla\cdot[\mathbf U(\rho E+p)]
=\nabla\cdot(k_f\nabla T)
+\nabla\cdot(\boldsymbol\tau\cdot\mathbf U)
+\rho\mathbf g\cdot\mathbf U+S_q,
\tag{5.83}
$$

$$
\rho=\rho(p,T).
\tag{5.84}
$$

总比能 $E=e+\tfrac12|\mathbf U|^2$。能量方程使温度、密度和压力形成封闭耦合。对理想气体，状态方程为

$$
\rho=\frac{p}{RT}.
\tag{5.85}
$$

压力基方法可以推广到可压缩流动，但压力修正方程必须同时反映速度修正和密度修正。

### 3.7.4 真实密度模型的压力耦合方程

真实密度模型直接采用状态方程 $\rho=\rho(p,T)$，不再假设密度只随温度变化，也不把密度变化限制在浮力项中。此时连续性方程同时包含速度散度和密度变化，压力修正方程必须同时反映**速度修正**和**密度修正**。若仍沿用不可压缩的 Poisson 压力方程，压力只能通过速度散度间接响应质量不平衡，无法描述压力变化引起的密度存储、压力随流动的对流输运以及超声速区的上游依赖。

下面从离散连续性方程出发，给出压力耦合方程的完整线性化推导。这里的“真实密度”指密度由状态方程计算，状态方程可以是理想气体，也可以是其他 $\rho(p,T)$ 关系；推导只要求 $\rho$ 对 $p$、$T$ 可微。式中的 $p$ 是绝对压力，状态方程和 $\Psi$ 均按绝对压力计算。对多组分混合物，密度还依赖组分质量分数，需在 $\rho'$ 中增加相应项；本节先讨论单组分情形。

#### 状态方程与密度修正的线性化

设当前线性化点为 $p^*$、$T^*$，对应密度为 $\rho^*=\rho(p^*,T^*)$。注意 $\rho^*$ 是本次压力求解前由状态方程算出的密度，不是旧时间层的 $\rho^n$；后者只出现在时间导数中。定义修正量

$$
\rho^{n+1}=\rho^*+\rho',
\qquad
\mathbf U_f^{n+1}=\mathbf U_f^*+\mathbf U_f',
\qquad
p^{n+1}=p^*+p'.
\tag{5.89}
$$

其中 $T'=T^{n+1}-T^*$ 为温度修正。将状态方程在 $(p^*,T^*)$ 处作一阶 Taylor 展开：

$$
\rho^{n+1}
=\rho^*+\left(\frac{\partial\rho}{\partial p}\right)_Tp'
+\left(\frac{\partial\rho}{\partial T}\right)_pT'
+O\bigl((p')^2,(T')^2,p'T'\bigr).
$$

记

$$
\Psi=\left(\frac{\partial\rho}{\partial p}\right)_T,
\qquad
\chi=\left(\frac{\partial\rho}{\partial T}\right)_p.
$$

对理想气体 $\rho=p/(RT)$，有

$$
\Psi=\frac1{RT}=\frac{\rho^*}{p^*},
\qquad
\chi=-\frac{p}{RT^2}=-\frac{\rho^*}{T^*}.
$$

对 Boussinesq 近似 $\rho=\rho_0[1-\beta(T-T_0)]$，有 $\Psi=0$、$\chi=-\rho_0\beta$。因此 $\Psi=1/c_T^2$，其中 $c_T=\sqrt{(\partial p/\partial\rho)_T}$ 为等温声速；$\Psi$ 越大，压力变化对密度的推动越强。

压力修正方程在固定温度下组装，即只保留压力引起的密度增量：

$$
\rho'\approx\left(\frac{\partial\rho}{\partial p}\right)_Tp'
=\Psi p',
\qquad
\Psi=\left(\frac{\partial\rho}{\partial p}\right)_T.
\tag{5.90}
$$

因此 $\rho'$ 不是独立未知量，而由 $p'$ 代数确定；压力方程仍是关于单一未知量 $p'$ 的标量方程，密度修正通过 $\Psi$ 进入其存储项和对流项。所得压力方程对 $p'$ 是线性的，非线性只体现在 $\rho^*$、$\Psi$、$Q_f^*$ 等系数中，通过外迭代更新。

温度修正 $\chi T'$ 的处理是真实密度模型与不可压缩模型的重要区别。能量方程通常在压力修正之后求解，因此 $T'$ 在本次压力求解中未知。可将 $\chi T'$ 作为延迟源项，或用上一外迭代的 $T'$ 估计；更常见的做法是压力修正只使用 $\Psi p'$，压力更新后由完整状态方程重算密度，能量方程更新温度后再次重算密度。外迭代收敛时 $p'\to0$、$T'\to0$，线性化与完整状态方程趋于一致。若温度变化对密度影响很强，延迟处理会减慢收敛，此时应增加外迭代次数，或对温度、密度实施亚松弛。把 $\chi T'$ 同时放入压力方程会形成压力—温度交叉耦合的非对称块系统，分离式求解通常避免这样做。

#### 界面质量流量与速度修正

对界面 $f$，定义体积流量和质量流量

$$
Q_f=\mathbf U_f\cdot\mathbf A_f,
\qquad
\dot m_f=\rho_fQ_f,
$$

其中 $\mathbf A_f$ 取为从所属单元 $P$ 指向相邻单元 $N$ 的外法向面积矢量。将 $n+1$ 时刻的质量流量在 $*$ 状态展开：

$$
\dot m_f^{n+1}
=(\rho_f^*+\rho_f')(Q_f^*+Q_f')
=\dot m_f^*+\rho_f^*Q_f'+Q_f^*\rho_f'+\rho_f'Q_f'.
$$

这里假定 $\dot m_f^*=\rho_f^*Q_f^*$，即界面质量流量与界面密度、体积流量使用同一套插值；否则线性化会引入额外的不一致误差。略去二阶小量 $\rho_f'Q_f'$，得到

$$
\dot m_f^{n+1}
\approx\dot m_f^*+\rho_f^*Q_f'+Q_f^*\rho_f',
\qquad
Q_f=\mathbf U_f\cdot\mathbf A_f,
\qquad
\dot m_f=\rho_fQ_f.
\tag{5.91}
$$

固定温度时 $\rho_f'=\Psi_fp_f'$。界面密度和 $\Psi_f$ 的插值必须与质量通量格式一致。压力对流项 $Q_f^*\Psi_fp_f'$ 通常按迎风取值：$Q_f^*>0$ 时取 $\Psi_f=\Psi_P$、$p_f'=p_P'$，$Q_f^*<0$ 时取 $N$ 侧值。这样既改善压力修正方程的对角占优，也使超声速区的压力修正保持上游依赖。密度 $\rho_f^*$ 可用迎风或中心插值，但质量、动量和能量方程必须使用同一个界面质量流量，否则各方程的守恒性会被破坏。

速度修正仍来自动量方程的线性化。与不可压缩情形一样，这里采用 SIMPLE 近似，忽略邻点速度修正，因此 $D_f$ 只由当地动量对角系数和 Rhie–Chow 插值确定。与式（5.11）、（5.24）一致，界面体积流量的修正可写为

$$
Q_f'=-D_f(\nabla p')_f\cdot\mathbf A_f,
$$

其中 $D_f$ 是界面动量插值给出的体积流量修正系数，具有 $\mathrm{m^3\,s\,kg^{-1}}$ 的量纲。在正交网格上

$$
Q_f'=-D_fA_f\frac{p_N'-p_P'}{\delta_f},
\qquad
\delta_f=\lVert\mathbf x_N-\mathbf x_P\rVert.
$$

定义质量流量修正系数

$$
C_f=\frac{\rho_f^*D_fA_f}{\delta_f},
$$

则

$$
\rho_f^*Q_f'=-C_f(p_N'-p_P').
$$

这里 $C_f$ 具有 $\mathrm{kg\,s^{-1}\,Pa^{-1}}$ 的量纲，与式（5.93f）中使用的系数完全相同。采用 SIMPLEC 时，$D_f$ 应换为修正后的动量对角系数；在非正交网格上，法向两点项隐式处理，非正交修正可延迟到外迭代。

#### 压力耦合方程的推导

式（5.75）已从速度散度角度说明密度变化对连续性的影响；实际离散采用守恒型质量通量，以便直接保证离散质量守恒，并避免把密度变化拆成非守恒源项带来的误差。为简洁，下面写出一阶隐式时间离散；BDF2 等高阶格式只需把时间导数换成相应的离散形式，压力存储项系数随之改变。对单元 $P$ 写出 $n+1$ 时刻的离散连续性方程：

$$
\frac{\rho_P^{n+1}-\rho_P^n}{\Delta t}V_P
+\sum_{f\in\mathcal F_P}\dot m_f^{n+1}=0.
$$

将 $\rho^{n+1}=\rho^*+\Psi p'$ 和式（5.91）代入，得

$$
\frac{\Psi_PV_P}{\Delta t}p_P'
+\sum_{f\in\mathcal F_P}\left[\rho_f^*Q_f'+Q_f^*\Psi_fp_f'\right]
=-\frac{\rho^*-\rho^n}{\Delta t}V_P
-\sum_{f\in\mathcal F_P}\dot m_f^*.
$$

再代入 $Q_f'=-D_f(\nabla p')_f\cdot\mathbf A_f$，即得

$$
\frac{\Psi_PV_P}{\Delta t}p_P'
+\sum_{f\in\mathcal F_P}
\left[Q_f^*\Psi_fp_f'
-\rho_f^*D_f(\nabla p')_f\cdot\mathbf A_f\right]
=-\frac{\rho^*-\rho^n}{\Delta t}V_P
-\sum_{f\in\mathcal F_P}\dot m_f^*.
\tag{5.92}
$$

式（5.92）左端三项依次对应密度存储、压力对流和压力扩散；右端是试探场的负质量残差，其中 $\rho^*-\rho^n$ 表示从旧时间层到当前线性化点的密度变化。$p_f'$ 可按迎风或其他相容格式插值。与不可压缩压力修正方程相比，式（5.92）额外包含：

- $\Psi_PV_P/\Delta t$ 对应的**可压缩存储项**；
- $Q_f^*\Psi_fp_f'$ 对应的**压力对流项**。

因此它不再是纯 Poisson 型方程，而是具有压力对流—扩散及存储结构的耦合方程。

在正交网格上，利用 $(\nabla p')_f\cdot\mathbf A_f\approx A_f(p_N'-p_P')/\delta_f$，式（5.92）化为

$$
\frac{\Psi_PV_P}{\Delta t}p_P'
+\sum_{f\in\mathcal F_P}
\left[Q_f^*\Psi_fp_f'+C_f(p_P'-p_N')\right]
=-\frac{\rho^*-\rho^n}{\Delta t}V_P
-\sum_{f\in\mathcal F_P}\dot m_f^*.
$$

这正是5.7.6节实际组装的系数形式。整理成标准代数方程

$$
a_Pp_P'=\sum_{N(P)}a_Np_N'+b_P,
$$

其中对每个内部面

$$
a_N=C_f+\max(-Q_f^*,0)\Psi_f,
\qquad
a_P=\frac{\Psi_PV_P}{\Delta t}
+\sum_{f\in\mathcal F_P}\left[C_f+\max(Q_f^*,0)\Psi_f\right],
$$

$$
b_P=-\frac{\rho^*-\rho^n}{\Delta t}V_P
-\sum_{f\in\mathcal F_P}\dot m_f^*.
$$

上述系数均用当前 $*$ 场计算，并在每次外迭代重新组装；求得 $p'$ 后按 $p^*\leftarrow p^*+\alpha_pp'$ 更新压力，进入下一次线性化。

对固定压力边界取 $p_b'=0$，因而边界面上的密度修正 $\rho_b'=\Psi_b p_b'=0$，该边界面仅对 $a_P$ 贡献速度修正项 $C_f$；对给定质量流量的边界，$\dot m_b'=0$，该面不进入压力修正方程的系数，但 $\dot m_b^*$ 仍保留在质量残差中。壁面质量流量为零。速度和压力均为零梯度的出流边界需额外计入密度修正，见式（5.93g）。

从式（5.92）可以清楚看出各系数的来源。$\Psi_PV_P/\Delta t$ 是压力变化引起的质量存储：$\Psi$ 越大，压力变化对密度的推动越强，压力方程的对角占优越明显；不可压缩极限 $\Psi\to0$ 时该项消失。$Q_f^*\Psi_f$ 是平均流动对压力修正的输运：它使压力方程具有对流性质，在超声速区尤其不能忽略，必须按上游方向离散。$C_f$ 来自速度修正，与不可压缩压力修正方程中的 $\rho dA$ 完全对应；它提供压力修正的椭圆扩散，使局部压力变化能够调整周围速度以满足连续性。

#### 极限情形与求解一致性

**不可压缩极限。** 当 $\rho=\rho_0$、$\Psi=0$ 时，式（5.92）退化为

$$
\sum_{f\in\mathcal F_P}C_f(p_P'-p_N')
=-\sum_{f\in\mathcal F_P}\dot m_f^*,
\qquad
C_f=\frac{\rho_0D_fA_f}{\delta_f},
$$

即5.2节的标准压力修正方程（5.14）。这说明式（5.92）是不可压缩压力修正方程在变密度、可压缩条件下的自然推广。

**Boussinesq 近似。** Boussinesq 模型取 $\Psi=0$、$\chi=-\rho_0\beta$，密度变化只保留在浮力项中，连续性方程仍为 $\nabla\cdot\mathbf U=0$。因此压力修正方程仍是式（5.14）的 Poisson 型方程，不需要存储项和压力对流项；温度通过浮力源项影响动量，而不直接进入连续性约束。

**理想气体与真实气体。** 理想气体给出 $\Psi=\rho/p=1/(RT)$，式（5.92）中的压力对流项与 $Q_f^*\rho_f^*/p_f^*$ 成正比；马赫数越高，压力对流越重要。对一般真实气体，$\Psi$ 由状态方程给出，可能随压力和温度强烈变化，此时应使用最新的 $p^*$、$T^*$ 计算 $\Psi$，并通过外迭代或牛顿线性化更新。式（5.92）本身不要求理想气体假设。

**温度耦合与更新次序。** 完整密度修正为 $\rho'=\Psi p'+\chi T'$。压力修正只使用 $\Psi p'$，温度项在能量方程更新后通过完整状态方程体现。每次压力修正后，应以 $p\leftarrow p+\alpha_pp'$ 更新压力，并由 $\rho=\rho(p,T)$ 重算密度；随后用同一压力修正更新界面质量流量，内部面按 $\dot m_f\leftarrow\dot m_f^*+C_f(p_P'-p_N')+\alpha_p Q_f^*\Psi_fp_f'$ 修正，与式（5.93f）一致。只更新压力而不更新密度，或让能量、组分方程使用未修正的质量流量，都会破坏质量和能量守恒。外迭代收敛时 $p'\to0$、$T'\to0$，线性化质量流量与 $\dot m=\rho Q$ 一致，离散连续性和状态方程同时满足。若对密度单独亚松弛，应保证用于下一次组装的密度与质量流量来自同一压力场，否则收敛过程会出现质量残差的伪振荡。

**矩阵性质与时间步。** 压力对流项采用迎风离散后，式（5.92）一般是非对称矩阵；不可压缩极限下对流项消失，矩阵退化为对称的 Poisson 型矩阵。因此可压缩压力方程通常采用 BiCGStab、GMRES 等非对称 Krylov 方法和 ILU 预处理，而不可压缩方程可使用 CG 和 ICC。非定常可压缩流动的存储项使压力方程在全 Neumann 边界下仍可能非奇异；稳态且无压力边界、无净通量时，压力水平仍可能不确定，需要压力参考或全局质量约束。压力方程隐式求解，不受显式密度基格式的声学 CFL 稳定性限制；但若要准确解析声波或强压缩波，时间步仍需分辨相应的时间尺度。稳态问题通过伪时间外迭代推进，此时存储项消失，压力对流项仍然保留，不能把式（5.92）退化为不可压缩 Poisson 方程。

总之，真实密度压力耦合方程的核心是把连续性方程中的密度变化同时线性化为速度修正和压力修正两部分：速度修正给出压力扩散，压力修正给出可压缩存储和压力对流。5.7.6节将给出该方程在程序中的具体系数、边界处理和更新次序。

### 3.7.5 可压缩能量方程与求解框架

可压缩流动必须求解能量方程，但求解变量应随流动模型选择。等温不可压缩流动不需要能量方程；Boussinesq 和自然对流等低马赫模型可求解温度或静焓；具有显著动能变化、强压缩波或激波的可压缩流动则宜直接求解**守恒形式的总能或总焓**。这样可把动能与热能的交换留在同一守恒变量中，避免把温度方程中的压力功和黏性功误当作可任意省略的小源项。

总比焓定义为 $H=h+K$，其中 $K=\tfrac12|\mathbf U|^2$，$h=e+p/\rho$ 为静比焓。由总能量方程和动量方程可得

$$
\frac{\partial\rho H}{\partial t}
+\nabla\cdot(\rho\mathbf U H)
=\frac{\partial p}{\partial t}
+\nabla\cdot(k_f\nabla T)
+\nabla\cdot(\boldsymbol\tau\cdot\mathbf U)
+\rho\mathbf f\cdot\mathbf U+S_q .
\tag{5.93}
$$

总焓方程只含压力的局部时间导数，不再含静焓方程中的 $\mathbf U\cdot\nabla p$；黏性作用则保留为功通量 $\boldsymbol\tau\cdot\mathbf U$，而不只是耗散 $\Phi=\boldsymbol\tau:\nabla\mathbf U$。二者满足 $\nabla\cdot(\boldsymbol\tau\cdot\mathbf U)=\mathbf U\cdot(\nabla\cdot\boldsymbol\tau)+\Phi$，因此把 $\Phi$ 单独加入总焓方程会漏掉黏性应力对宏观动能的再分配。

有限体积离散时，总焓对流使用与连续性、动量相同的压力修正后质量流量 $\dot m_f$，内部面只构造一个通量并以相反符号加入相邻单元。黏性功也按同一内部面通量组装。这样的通量结构是保持整体能量平衡和表示间断跳跃关系的基础，但激波位置和厚度仍取决于完整方程组、空间格式、限制器与网格；不能仅凭选用总焓变量就宣称自动获得准确的 Rankine–Hugoniot 解。

对单组分常 $c_p$ 理想气体，$h=c_pT$（允许相差任意统一参考常数），恢复温度为

$$
T=\frac{H-K}{c_p},\qquad \rho=\frac{p}{RT}.
$$

若 $c_p=c_p(T)$ 或存在多组分，则应由 $H-K=\sum_kY_kh_k(T)$ 反算温度，并用混合物定压热容作牛顿迭代或采用等价的分段求逆；$h_k$ 的参考焓和生成焓必须与组分方程及反应模型一致。包含生成焓时，反应热已经体现在混合焓中，不能再重复添加一个反应热源。

直接以 $H$ 为线性未知量时，热传导还不能简单写成 $k_f\nabla H/c_p$。对常 $c_p$，应使用

$$
k_f\nabla T=\frac{k_f}{c_p}\nabla H-\frac{k_f}{c_p}\nabla K,
$$

其中动能扩散修正可在外迭代中延迟处理，黏性功通量同样使用当前速度和应力显式组装；外迭代收敛后，这些延迟项趋于一致。温度恢复后必须检查 $T>0$，再更新密度和温度相关物性。亚松弛作用于 $H$ 时，温度更新量仍可作为收敛判据之一。

边界条件也必须从静温与速度一致地转换。定温进口或壁面给定 $H_b=h(T_b)+\tfrac12|\mathbf U_b|^2$；绝热边界要求 $\partial T/\partial n=0$，在非零边界动能梯度下并不等价于 $\partial H/\partial n=0$。无滑移绝热壁面的黏性功通量为零，但近壁单元仍可能存在动能扩散修正。零梯度出流可取 $H_b=H_P$；有回流时，回流总焓必须与假定的回流静温和速度一致。

一种真实密度、压力基 SIMPLE 的时间步流程为：

1. 给定 $\mathbf U^n$、$\dot m_f^n$、$\rho^n$、$p^n$、$H^n$，并由 $H^n$ 和速度恢复 $T^n$。
2. 组装并求解动量方程，得到 $\mathbf U^*$。
3. 由状态方程计算 $\rho^*$，通过 Rhie–Chow 插值形成 $\dot m_f^*$。
4. 组装并求解含可压缩存储和压力对流项的 $p'$ 方程。
5. 修正速度、界面质量流量、密度和压力。
6. 用同一套 $\dot m_f$ 求解总焓方程，由最新 $H$ 和 $\mathbf U$ 恢复温度，再更新密度与热物性。
7. 求解组分、湍流或其他标量输运方程；多组分能量方程还须包含组分扩散携带的焓，并统一焓参考。
8. 检查所有场的更新量、离散连续性、状态方程一致性以及局部和全局能量平衡；未收敛则继续本时间步外迭代。
9. 收敛后更新 $\mathbf U$、$p$、$\rho$、$H$ 等旧时间层并推进 $t\leftarrow t+\Delta t$。

因此，本程序的可压缩路径以 $\mathbf U$、$p$、$H$ 为主要求解变量，$T$ 是热力学恢复量；Boussinesq 路径仍以求解 $T$ 为宜。压力、总焓、恢复温度、密度和界面流量必须按相容次序更新，不能只替换未知量符号而沿用温度方程的源项。

### 3.7.6 本程序的 Boussinesq 与理想气体实现

本项目的二维同位网格求解器实现了式（5.78）—（5.80）的 Boussinesq 模型，以及理想气体（单组分 `ideal_gas` 或第3.11—3.12节的多组分反应混合气 `ideal_gas_mixture`）的真实密度可压缩模型。通过 `flow_model = incompressible`、`boussinesq` 或 `compressible` 选择；缺省仍为原来的不可压缩常密度算法。单组分可压缩模型使用 `material_model = ideal_gas`，并给定 `gas_constant`、`specific_heat`、`thermal_conductivity` 和 `viscosity`。这里的“真实密度”指直接由状态方程计算 $\rho(p,T)$，并不表示已经实现非理想真实气体状态方程。

#### 浮力与温度方程的离散

Boussinesq 动量方程使用静水修正压力 $p_{rgh}$。单元 $P$ 的浮力右端项按控制体积分：

$$
\mathbf b_{P,b}=-\rho_0\beta(T_P-T_0)\mathbf gV_P.
\tag{5.93a}
$$

重力以外的 `body_force` 同样乘以 $\rho_0V_P$。这里的 $V_P$ 不可省略，否则源项会随网格加密而被人为放大。密度在对流、扩散和时间项中仍取 $\rho_0$，不在状态方程中更新。

两种热模型都复用第2章的守恒标量输运算子，但采用不同的求解变量。Boussinesq 模型以温度为未知量、$c_p$ 为常数，实际组装

$$
\frac{\partial\rho T}{\partial t}
+\nabla\cdot(\rho\mathbf UT)
=\nabla\cdot\left[\left(\frac{k_f}{c_p}
+\frac{\mu_t}{Pr_t}\right)\nabla T\right]
+\frac{S_q}{c_p}.
\tag{5.93b}
$$

可压缩模型以总比焓 $H=c_pT+K$ 为未知量，实际求解

$$
\frac{\partial\rho H}{\partial t}
+\nabla\cdot(\rho\mathbf UH)
=\frac{\partial p}{\partial t}
+\nabla\cdot\left[\Gamma_H(\nabla H-\nabla K)\right]
+\nabla\cdot(\boldsymbol\tau\cdot\mathbf U)
+\rho\mathbf f\cdot\mathbf U+S_q,
\qquad \Gamma_H=\frac{k_f}{c_p}+\frac{\mu_t}{Pr_t},
\tag{5.93c}
$$

层流计算时 $\mu_t=0$，启用可压缩 RANS 湍流时自动计入 $\mu_t/Pr_t$。$\Gamma_H\nabla H$ 的法向两点部分进入隐式矩阵，$-\Gamma_H\nabla K$ 和黏性功以保守内部面通量延迟到外迭代；因此它们不会退化为只在一个单元内计算的黏性耗散源。黏性应力与可压缩动量方程一致：

$$
\boldsymbol\tau=\mu_{\mathrm{eff}}\left[\nabla\mathbf U+(\nabla\mathbf U)^T\right]
-\frac23\mu_{\mathrm{eff}}(\nabla\cdot\mathbf U)\mathbf I .
\tag{5.93d}
$$

`viscous_dissipation` 为兼容原配置而保留，在可压缩总焓路径中控制的是完整的 $\nabla\cdot(\boldsymbol\tau\cdot\mathbf U)$，缺省启用；Boussinesq 路径不使用该功通量。能量求解后立即按 $T=(H-K)/c_p$（多组分时按牛顿反演）恢复温度并更新密度。Euler/BDF2 时间项分别存储总焓、密度、压力和速度的旧时间层；温度只是恢复量，不再作为可压缩能量矩阵的解向量。

温度边界仍在每个 `[boundary.NAME]` 中用 `temperature` 指定：`fixedValue T`、`totalTemperature T0`、`zeroGradient`（或 `adiabatic`），以及 `fixedHeatFlux q`。可压缩定温边界自动构造 $H_b=c_pT_b+K_b$；亚声速等熵总温/总压进口自动按总压 $p_0$、总温 $T_0$ 及来流方向由等熵关系计算边界静温、静压、速度与密度；零梯度边界施加零法向静温梯度，并相消隐式总焓扩散与动能修正，而不是错误地强加 $H_b=H_P$ 的导热条件。`fixedHeatFlux q` 的 $q$ 单位为 W/m²，以进入流体为正：Boussinesq 方程右端增加 $qA_f/c_p$，可压缩总焓方程右端增加 $qA_f$。均匀 `heat_source` 的单位均为 W/m³。Tecplot 输出中的 `H0` 为单元总比焓，可用于直接检查 $H=c_pT+K$ 和绝热流动的总焓守恒。

#### 可压缩压力修正的具体组装

压力基可压缩求解使用**绝对静压**，不是表压。`initial_pressure` 和所有 `pressure = fixedValue ...`、`totalPressure ...` 均必须为正的绝对压力；稳态问题至少需要一个定压或总压边界。理想气体线性化系数为

$$
\rho=\frac{p}{RT},\qquad
\Psi=\left(\frac{\partial\rho}{\partial p}\right)_T=\frac{\rho}{p}.
$$

设时间离散写成 $D_t\rho=a_0\rho^*-a_1\rho^n-a_2\rho^{n-1}$。由于压力更新采用亚松弛 $p\leftarrow p^*+\alpha_p p'$，相应的密度线性化增量为 $\rho'=\alpha_p\Psi p'$，程序实际组装求解的压力修正方程为

$$
\begin{aligned}
&\alpha_p\Psi_PV_Pa_0p_P'
+\sum_{f\in\mathcal F_P}\left[\alpha_p Q_f^*\Psi_{f,\mathrm{up}}p_{f,\mathrm{up}}'
+C_f(p_P'-p_N')\right]\\
&\quad=-V_P(a_0\rho_P^*-a_1\rho_P^n-a_2\rho_P^{n-1})
-\sum_{f\in\mathcal F_P}\dot m_f^* ,
\end{aligned}
\tag{5.93e}
$$

其中 $C_f=\rho_fD_fA_f/\delta_f$ 来自与 Rhie–Chow 插值相同的动量对角系数，$Q_f^*=\dot m_f^*/\rho_f^*$，密度压力对流项采用迎风单元。稳态时 $a_0=a_1=a_2=0$，但压力对流项仍保留，不能把可压缩稳态压力方程退化为不可压缩 Poisson 方程。记内部面 $f$ 的属主单元为 $O$、相邻单元为 $N$，内部面质量流量按下式一致修正：

$$
\dot m_f\leftarrow\dot m_f^*
+C_f(p_O'-p_N')
+\alpha_p Q_f^*\Psi_{f,\mathrm{up}}p_{f,\mathrm{up}}'.
\tag{5.93f}
$$

给定速度且未给定压力的边界（如给定速度进口）在本次 $p'$ 求解中保持其边界质量流量不变，压力和温度更新后再由状态方程重算边界密度；这相当于把该边界的 $Q_f^*\rho_f'$ 延迟到下一次外迭代，可避免进口负对角项造成的启动不稳定。对于等熵总压/总温进口（`pressure = totalPressure p0`、`temperature = totalTemperature T0`），由一维等熵质量通量对静压的解析导数可得线性化对角贡献 $a_{P,b}\mathrel{+}=\alpha_p A_{\mathrm{eff}}(1-M^2)/U$（亚声速 $M<1$ 时严格非负）。速度和压力均为零梯度的出流边界则必须按式（5.93g）同时修正出口密度和质量流量。固定压力边界取 $p_b'=0$，仅贡献 $C_f$。由于式（5.93e）一般非对称，可压缩压力方程缺省使用 BiCGStab 和 ILU，而不是不可压缩方程常用的 CG 和 ICC。

每次压力修正后，以 $p\leftarrow p+\alpha_pp'$ 更新绝对压力，并立即由 $\rho=p/(RT)$ 更新密度。总焓求解后先恢复温度，再次更新密度和物性。Euler/BDF2 时间项分别存储当前、旧和次旧密度、总焓、压力与速度；因此时间存储项使用对应时间层的密度，而不是把当前密度乘到所有旧值上。外迭代除速度、压力和质量残差外，还检查恢复温度与密度更新量。

典型设置为：

```ini
flow_model = boussinesq
material_model = constant
density = 1.0
viscosity = 0.71
thermal_conductivity = 1.0
specific_heat = 1.0
thermal_expansion = 0.001
reference_temperature = 300.5
initial_temperature = 300.5
gravity = 0 -7100000

[boundary.hot]
velocity = noSlip
pressure = zeroGradient
temperature = fixedValue 301.0
```

```ini
flow_model = compressible
material_model = ideal_gas
gas_constant = 287.0
specific_heat = 1005.0
thermal_conductivity = 0.025
viscosity = 1.8e-5
initial_pressure = 101325
initial_temperature = 300
pressure_ksp = bcgs
pressure_pc = ilu
```

本章的可压缩实现聚焦于二维理想气体压力基框架，并已在第3.11—3.12节进一步扩展至**可压缩多组分变物性流动、变密度 RANS 湍流（$k$–$\varepsilon$ 与 SST-2003）以及多步化学反应燃烧**；非理想真实气体状态方程与大涡模拟仍属后续扩展内容。高马赫数问题在同一压力基 SIMPLE 框架中用迎风压力对流、相容质量流量修正和出口密度修正求解，见5.7.7节。对流默认采用二阶迎风重构，可选用 `barth_jespersen` 或光滑的 `venkatakrishnan` 限制器抑制间断附近的越界；激波分辨率仍受网格、限制器和耗散参数限制。Boussinesq 模型同样可与层流/RANS 框架组合，其湍流热扩散采用 $\mu_t/Pr_t$。

验证算例位于 `cases/boussinesq_cavity/`、`cases/compressible_conduction/`、`cases/compressible_closed_heating/`、`cases/compressible_nozzle/` 和 `cases/compressible_bump/`。`make validate-thermal` 会执行全部理想气体可压缩单场验证，下面给出三组基础理想气体基准算例的详细配置与结果分析：

1. **零流速理想气体稳态导热与状态方程验证（`ideal_gas_conduction`）**
   - **算例描述**：长 $L=0.1\ \mathrm{m}$ 矩形域（80 个均匀四边形单元），左右两端给定恒温 $T(0)=300\ \mathrm{K}$、$T(0.1)=400\ \mathrm{K}$ 及绝对静压 $p=101325\ \mathrm{Pa}$，上下壁面绝热滑移，理想气体常数 $R=287\ \mathrm{J/(kg\cdot K)}$。无流动时精确解析解为线性温度分布 $T(x)=300+1000x$、均匀压力 $p=101325\ \mathrm{Pa}$ 及变密度分布 $\rho(x)=101325/[287\,T(x)]$。
   - **结果与分析**：求解器仅需 2 步外迭代即达到收敛，速度与压力误差为零；温度和密度相对 $L_2$ 误差分别为 **$3.08\times10^{-11}$** 与 **$3.21\times10^{-11}$**，总焓闭合关系 $|H-c_pT-K|/|H|=2.88\times10^{-13}$。补充测试中将左端改为定热流边界 `fixedHeatFlux 2.5` 后同样在 2 步内将误差压低至 $1.04\times10^{-8}\ \mathrm{K}$，隔离验证了理想气体状态方程、总焓热传导离散以及向内为正的热流边界符号。

2. **封闭容器瞬态均匀内热源加热（`closed_heating`）**
   - **算例描述**：采用同一 80 单元区域，四壁全部改为绝热无滑移且不设任何固定压力边界；理想气体初始静止于 $T_0=300\ \mathrm{K}$、$p_0=101325\ \mathrm{Pa}$（$\rho_0=1.176829\ \mathrm{kg/m^3}$），施加均匀体积热源 $S_q=1000\ \mathrm{W/m^3}$，采用后向 Euler 格式以 $\Delta t=0.01\ \mathrm{s}$ 推进 10 步至 $t=0.1\ \mathrm{s}$。因总质量与容积恒定，密度严格不变，由热力学第一定律 $\rho_0 c_v\,\mathrm dT/\mathrm dt=S_q$ 得精确解 $T(0.1)=300.118348\ \mathrm{K}$、$p(0.1)=101364.972\ \mathrm{Pa}$。
   - **结果与分析**：全封闭无定压边界的瞬态问题完全依靠式（5.93e）中的可压缩存储项 $\alpha_p\Psi_P V_P a_0 p_P'$ 消除压力矩阵奇异性，并直接检验总焓方程（5.93c）中 $\partial p/\partial t$ 压力功项的必要性（若漏掉 $\partial p/\partial t$，定容加热将误用 $c_p$ 而非 $c_v=c_p-R$，导致温升偏低 $28.6\%$！）。实测 $t=0.1\ \mathrm{s}$ 时刻温度与压力相对 $L_2$ 误差分别为 **$9.33\times10^{-11}$** 与 **$9.32\times10^{-11}$**，密度守恒相对误差 **$2.69\times10^{-13}$**，总焓闭合误差 **$1.87\times10^{-13}$**，单元质量不平衡 **$3.60\times10^{-18}$**。

3. **二维亚声速等熵收缩喷管（`nozzle_coarse` / `medium` / `fine`）**
   - **算例描述**：平面收缩喷管长 $L=4.0\ \mathrm{m}$，入口高 $0.2\ \mathrm{m}$、出口高 $0.1\ \mathrm{m}$，上下壁面为直线绝热滑移壁；无黏无导热理想气体（$R=287\ \mathrm{J/(kg\cdot K)}$、$c_p=1005\ \mathrm{J/(kg\cdot K)}$）。入口给定与 $U_{\mathrm{in}}=100\ \mathrm{m/s}$、$T_{\mathrm{in}}=300\ \mathrm{K}$、$p_{\mathrm{in}}=10^5\ \mathrm{Pa}$（$M_{\mathrm{in}}\approx0.289$）等熵相容的滞止状态 $p_0=105928.67\ \mathrm{Pa}$、$T_0=304.975\ \mathrm{K}$（总压/总温入口，流向 $+x$）。若改为固定入口速度、压力零梯度，入口压力（熵水平）无约束，边界的一阶误差会使整个压力场整体平移约 $3\times10^{-3}$ 且不随网格收敛，故本例采用滞止状态入口；出口按准一维等熵解析解给定静压 $p_{\mathrm{out}}=72039.249\ \mathrm{Pa}$（对应出口 $M_{\mathrm{out}}\approx0.763$、$U_{\mathrm{out}}=252.81\ \mathrm{m/s}$、$T_{\mathrm{out}}=273.18\ \mathrm{K}$）。在 `40 × 4`（160）、`60 × 6`（360）、`80 × 8`（640）三套网格上采用二阶迎风与 Barth–Jespersen 限制器求解。
   - **结果与分析**：三套网格与准一维等熵解析解的相对 $L_2$ 误差汇总如下表及图5.5所示。

| 喷管网格 | 单元数 | 迭代步数 | 压力 $L_2$ | 密度 $L_2$ | 温度 $L_2$ | 速度 $L_2$ | 总焓 $L_2$ | 最大质量不平衡 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `40 × 4` | 160 | 1,553 | 0.0998% | 0.120% | 0.0831% | 0.757% | $7.54\times10^{-10}$ | $1.78\times10^{-15}$ |
| `60 × 6` | 360 | 1,790 | 0.0418% | 0.0651% | 0.0442% | 0.390% | $6.78\times10^{-10}$ | $8.88\times10^{-16}$ |
| `80 × 8` | 640 | 2,100 | 0.0228% | 0.0447% | 0.0282% | 0.241% | $7.79\times10^{-10}$ | $8.88\times10^{-16}$ |

所有四个热力学与流动物理量的误差随网格加密单调递减，细网格压力、密度、温度、速度相对 $L_2$ 误差分别低至 **$0.0228\%$、$0.0447\%$、$0.0282\%$ 和 $0.241\%$**（压力误差约二阶收敛）；同时绝热流动中全场总焓守恒相对 $L_2$ 误差仅为 **$7.79\times10^{-10}$**，证实总焓方程无损传递了机械能与热能之间的等熵转化。细网格中存在的少量残余速度差异（$0.24\%$）主要来自收缩壁面诱发的真实二维横向速度分量（最大约 $2.42\ \mathrm{m/s}$），这正是二维解相对于准一维理论模型的真实物理差异。

![亚声速等熵缩放喷管轴向压力、温度、密度与速度剖面](../validation/figures/compressible_nozzle_profiles.svg)

**图5.5** 理想气体可压缩 SIMPLE 求解器在亚声速收缩喷管中的轴向分布与准一维等熵解析解对比（细网格压力相对 $L_2$ 误差 $0.0228\%$，总焓守恒误差 $7.79\times10^{-10}$）。

**流场等值线分析。** 图5.5a 给出 `80 × 8` 细网格的压力、Mach 数、温度、横向速度等值线，以及压力相对准一维解的偏差；蓝色细线为数值解，浅红粗线为准一维等熵解对应的同一组等值（准一维解只依赖 $x$，等值线是竖直线）。

1. **压力、Mach 数与温度。** 三个量的数值等值线与准一维等值线几乎重合，说明流动主体是准一维的。等值线沿流向变密：面积比由 $2:1$ 收缩使速度由 $100\ \mathrm{m/s}$ 增至约 $253\ \mathrm{m/s}$，Mach 数由 $0.289$ 增至 $0.761$（准一维解 $0.763$），压力和温度随之降低，越靠近出口 $\mathrm dp/\mathrm dx$ 越大。
2. **二维修正。** 数值等值线并非严格竖直，而是向下游微微弯曲，这是壁面斜率（$\mathrm dh/\mathrm dx=-0.0125$）使流线向轴线收拢造成的：横向速度 $U_y$ 的等值线关于轴线反对称，在轴上为零，向壁面线性增大，向出口方向随流速增大；细网格上最大 $|U_y|=2.42\ \mathrm{m/s}$，与准一维模型预期的 $U_y\approx U_x\,(\mathrm dh/\mathrm dx)\,y/h$ 同量级（壁面处出口约 $3\ \mathrm{m/s}$）。这一二维分量是准一维解析解没有的，也是速度误差（$0.24\%$）的主要来源。
3. **压力误差分布。** 压力偏差图中，除两处外全场偏差在 $-0.04\%\sim+0.02\%$ 以内，零等值线位于 $x\approx2.6$。第一处是入口附近，偏差上升到 $+0.09\%$，出现在入口起始的一两列单元内；第二处是紧邻出口的最后一列单元，偏差升至 $+0.25\%$，等值线在此处密集，这是出口压力固定而速度、温度零梯度外推只有一阶精度所致，并不向上游传播。压力 $L_2$ 误差 $0.0228\%$ 因此主要来自这一列边界单元。

![亚声速收缩喷管压力、Mach 数、温度、横向速度与压力误差等值线](../validation/figures/compressible_nozzle_contours.svg)

**图5.5a** 喷管细网格的压力、Mach 数、温度、横向速度等值线（蓝色为数值解，浅红为准一维等熵解），以及压力相对准一维解的偏差 $(p-p_{1D})/p_{1D}\times10^3$（图中纵轴被拉伸）。图由 `python3 cases/plot_thermal_contours.py` 生成。

### 3.7.7 压力基高马赫 SIMPLE 与鼓包流动

本程序的可压缩计算统一采用压力基 SIMPLE/SIMPLEC，不使用密度基守恒变量求解器。主要未知量为 $\mathbf U$、$p$ 和总焓 $H$，温度由 $T=(H-K)/c_p$ 恢复，密度再由 $\rho=p/(RT)$ 更新。高马赫数计算仍求解式（5.93e）的压力修正方程：速度修正提供压力扩散项，密度修正提供压力存储和压力对流项。内部面的 $\alpha_p Q_f^*\Psi_fp_f'$ 按质量流量方向迎风取值，因此超声速区的压力修正保持上游依赖，而不被处理成纯椭圆 Poisson 方程。

动量和总焓方程采用有限体积守恒形式。所有对流通量默认使用二阶迎风：隐式矩阵保留一阶迎风系数，外迭代中再加入线性重构的延迟修正。设质量流量确定的上游单元为 $U$，则界面值为 $\phi_f=\phi_U+\alpha_U\mathbf g_U\cdot(\mathbf x_f-\mathbf x_U)$；无限制器时 $\alpha_U=1$。程序不再提供中心/迎风混合系数。

`gradient_limiter = barth_jespersen` 或 `venkatakrishnan` 时，$\alpha_U$ 按第2.5.4.6节由局部单元/邻居极值和界面形心检查点计算；`gradient_limiter = none` 为缺省。矢量各分量分别作为标量限制。限制只作用于对流重构（以及可压缩界面密度重构），压力修正、Rhie–Chow 插值和扩散项仍使用未限制梯度，以保持压力—速度修正的一致性。Venkatakrishnan 限制器的光滑参数 $\varepsilon^2=(Kh)^3$ 由 `limiter_smoothness`（$K$，缺省 $0.3$）给出。

另有三种基于梯度比的面限制器 `minmod`、`van_leer`、`van_albada`（TVD，Sweby 形式）。对上游单元 $C$、下游单元 $D$，定义 $r=\dfrac{\phi_C-\phi_U}{\phi_D-\phi_C}=\dfrac{2\,\nabla\phi_C\cdot\mathbf d_{CD}}{\phi_D-\phi_C}-1$（$\phi_U$ 为虚拟上游值），面值取

$$
\phi_f=\phi_C+w\,\psi(r)\,(\phi_D-\phi_C),\qquad
\psi_{\mathrm{minmod}}=\max[0,\min(r,1)],\quad
\psi_{\mathrm{vL}}=\frac{2r}{1+r}\ (r>0),
\tag{5.93j}
$$

其中 $w$ 为界面在 $C\to D$ 连线上的相对位置（均匀网格为 $1/2$），$r\le0$ 时 $\psi=0$（退化为一阶迎风）。与单元极值限制器相比，面限制器直接约束每个界面的重构值不超过上下游单元值，激波后的重构不会出现过冲。程序不含 Riemann 求解器，激波厚度（两到三个单元）和峰值仍依赖网格与限制器。

亚声速出口给定静压并取 $p_b'=0$。超声速出口的速度、温度和压力均为零梯度，不能用固定的出口静压代替物理外推。对质量流量为正的零梯度出流面，压力方程和质量流量修正必须包含出口密度修正：

$$
a_{P,b}\mathrel{+}=\alpha_p\max(Q_b^*,0)\Psi_P,
\qquad
\dot m_b\leftarrow\dot m_b^*+\alpha_p\max(Q_b^*,0)\Psi_Pp_P',
\qquad Q_b^*=\dot m_b^*/\rho_b^*.
\tag{5.93g}
$$

若省略这一项，压力方程会漏掉出流面的密度修正，单元质量残差也不能按同一 $p'$ 更新。固定速度且固定压力的超声速入口质量流量保持给定值；滑移壁面的质量流量为零。

**算例定义。** 鼓包算例位于 `cases/compressible_bump/`。通道长3、高1，鼓包弦长1并位于下壁面 $1\le x\le2$。圆弧半径及型面为

$$
R=\frac{h^2+(c/2)^2}{2h},
\qquad y=h-R+\sqrt{R^2-(x-1.5)^2}.
\tag{5.93h}
$$

亚声速和跨声速无黏算例取 $h=0.1$，超声速算例取 $h=0.04$，三者均给定滑移绝热壁面。文献中亚声速与跨声速鼓包的"Mach 数"是**等熵出口马赫数**（Eidelman 等，1984）：进口给定总压 $p_0$、总温 $T_0$，出口静压取该马赫数对应的等熵静压

$$
p_{\mathrm{out}}=p_0\Bigl(1+\tfrac{\gamma-1}{2}M_{\mathrm{exit}}^2\Bigr)^{-\gamma/(\gamma-1)}.
\tag{5.93i}
$$

亚声速算例 $p_0=101325\ \mathrm{Pa}$、$T_0=315\ \mathrm K$、$M_{\mathrm{exit}}=0.5$，$p_{\mathrm{out}}=85418.918\ \mathrm{Pa}$；跨声速算例 $p_0=140513.23\ \mathrm{Pa}$、$T_0=316.224\ \mathrm K$、$M_{\mathrm{exit}}=0.675$，$p_{\mathrm{out}}=103551.512\ \mathrm{Pa}$。超声速算例进口 $M=1.4$（$T=300\ \mathrm K$、$p=101325\ \mathrm{Pa}$），出口零梯度。无激波流动等熵，总压损失只来自数值耗散；有激波时总压损失使进口马赫数略低于出口等熵马赫数（跨声速算例进口为 $0.666$）。

**原结果与参考解不符的原因及修正。** 修正前三个算例与文献吻合不佳，原因有四（第4条是激波后的数值振荡）：

1. **出口压力输入有误**（算例定义错误）。旧输入文件的出口静压为 $84606.375\ \mathrm{Pa}$ 和 $101300\ \mathrm{Pa}$，按式（5.93i）对应出口等熵马赫数 $0.514$ 和 $0.700$，而同一文件的初始场却是 $M=0.5$ 和 $0.675$ 的状态。亚声速算例因此进出口马赫数不等，前后对称性被破坏；跨声速算例的背压偏低，使超声速泡和激波过强（$M_{\max}=1.385$）并后移到 $x_s=1.80$，出口上/下壁马赫数 $0.700/0.602$ 与 Favini 等的 $0.670/0.615$ 相差 $0.030/0.013$。改为式（5.93i）后，同一粗网格的出口马赫数为 $0.675/0.626$，激波位于 $x_s=1.75$。
2. **网格过粗**。$90\times24$ 网格的激波、鼓包前后缘滞止点都只有两三个单元，且数值耗散使峰值偏低。本节改用 $90\times24$、$180\times48$、$360\times96$ 三套网格做网格收敛研究。
3. **线性求解器与迭代设置**。细网格上 BiCGStab 对几乎收敛的方程误判 `KSP_DIVERGED_DTOL`（残差相对于极小的初始残差增长 $10^4$ 倍即判发散）而中止计算，现放宽发散容限并在 BiCGStab 失败时改用 GMRES(100)；另外把 SIMPLE 改为 SIMPLEC（亚声速和跨声速 $\alpha_u=0.9,\ \alpha_p=1,\ \alpha_T=0.9$，超声速 $0.7/0.8/0.7$），并将收敛判据取为每步最大变化量 $10^{-2}$（压力变化量以 Pa 计，相当于压力水平的 $10^{-7}$）。三种流态在 $360\times96$ 网格上分别用 $482$、$1{,}099$、$1{,}027$ 步收敛；在 $180\times48$ 跨声速网格上，SIMPLE（$0.5/0.3/0.5$）需要 $3{,}789$ 步，SIMPLEC（$0.9/1/0.9$）只需 $931$ 步，两者的解（$M_{\max}=1.3364$）完全一致；SIMPLE 在 $\alpha_u=0.7,\ \alpha_p=0.5$ 时起算阶段就出现负压，不能靠增大松弛因子提速。
4. **激波后的数值振荡**（离散格式缺陷）。修正出口压力后，$360\times96$ 网格上的跨声速解在激波后仍明显振荡：下壁压力在激波后一个单元升到 $100\ \mathrm{kPa}$，随后回落到 $87\ \mathrm{kPa}$，再升至 $94\ \mathrm{kPa}$（相对于激波压升 $55\ \mathrm{kPa}$ 回落约 $24\%$），壁面 Mach 数在 $0.67\to0.80\to0.74$ 之间起伏（$C_p$ 过冲约 $0.4$），超声速算例的等值线在后缘及反射激波后也出现波纹。这种振荡随加密不减小（$180\times48$ 网格的回落为 $14\%$，粗网格激波只有两三个单元，不出现回落），且熵 $\ln(p/\rho^\gamma)$ 在激波后几个单元以外基本不变（波动 $\le0.003$），所以它是动量方程中压力与速度的等熵色散振荡，而不是耗散不足造成的熵误差。逐项排查如下：
   - **限制器类型无关**。Venkatakrishnan 的 $K=0.3$ 与 $K=10$ 给出相同的振荡；在 $180\times48$ 网格上改用 `van_leer`、`van_albada`、`minmod` 面限制器只使回落由 $14\%$ 降到 $13\%$、$10\%$、$6\%$，在 $360\times96$ 网格上 `minmod` 仍有 $14\%$。
   - **能量方程与 Rhie–Chow 无关**。总焓在整个流场基本均匀，能量对流取一阶或二阶结果相同；把 Rhie–Chow 压力耗散项放大 $2\sim4$ 倍几乎不改变振荡。
   - **压力梯度才是原因**。动量源项原先使用最小二乘压力梯度 $\nabla p_P$，它不是界面力之和，相邻单元的压力力不互为反力，激波处动量不守恒，Rankine–Hugoniot 关系只近似成立，激波后出现色散波列（与第3.2.9节三角形网格上的原因相同）。改用 Green–Gauss 梯度 $V_P\nabla p_P=\sum_f p_f\mathbf A_f$（`pressure_gradient = gauss`，现为可压缩流的缺省值）后压力力严格守恒；与 `minmod` 联用时，$360\times96$ 网格的激波后回落降到压升的 $0.9\%$、Mach 数回升降到 $0.017$，激波宽度由 $5\sim6$ 个单元缩到 $2\sim3$ 个单元。
   - **弯曲壁面的压力外推**。Green–Gauss 梯度使用壁面压力 $p_b$；零梯度的 $p_b=p_P$ 忽略滑移壁面上的离心项 $\partial p/\partial n=\rho|\mathbf U_t|^2\kappa$，在弯曲壁面产生 $O(h)$ 的压力力误差，亚声速等熵解的对称误差由此从 $0.0053$（最小二乘）升到 $0.015$。程序选项 `wall_pressure_curvature = true` 按法向动量平衡 $p_b=p_P-\rho\,\mathbf n\cdot(\mathbf U\cdot\nabla)\mathbf U\,(\mathbf d\cdot\mathbf n)$ 修正壁面压力，使对称误差降到 $0.0064$（总压误差 $L_2=3.2\times10^{-4}$）。

**评价量。** 亚声速无激波流动是等熵的，总压误差 $e_{p_0}=p_0/p_{0,\mathrm{in}}-1$ 应为零，且解关于 $x=1.5$ 对称（两个拐角都是内角 $157.4^\circ$ 的滞止型奇点，故对称性比较排除 $|x-1|<0.15$ 与 $|x-2|<0.15$）。跨声速和超声速与文献比较壁面压力系数 $C_p=(p-p_\infty)/(\tfrac12\gamma p_\infty M_\infty^2)$（$p_\infty,M_\infty$ 取进口面平均值，文献 $C_p$ 以进口自由流为基准）和壁面 Mach 数；壁面值取紧邻壁面一层单元的值，并取最细网格与粗网格的 Richardson 外推 $\phi_\infty=\phi_f+(\phi_f-\phi_m)/(2^q-1)$（$q$ 为三网格观测阶）。文献曲线是从图中数字化得到的（`reference/bump/wall_reference_digitized.csv`），读数不确定度约为一个像素（Mach $0.004$、$C_p$ $0.007$、$x$ $0.01$），RMS 比较排除激波及滞止拐角附近的窗口。

下表汇总三种流态在三套网格上的结果（`make validate-bump`，结果见 `validation/bump_metrics.csv` 与 `validation/bump_validation.md`）：

| 流态 | 网格 | 迭代步数 | $M_{\max}$ | 出口上/下壁 Mach | 关键量 | 与参考比较 |
|---|---|---:|---:|---|---|---|
| **亚声速** $M_{\mathrm{exit}}=0.5$ | $90\times24$ | 265 | $0.6845$ | $0.5003/0.4880$ | 总压误差 $L_2=1.27\times10^{-3}$；对称误差 $0.0116$ | 等熵解：总压误差 $0$、对称 |
| | $180\times48$ | 297 | $0.6921$ | $0.5002/0.4917$ | $6.23\times10^{-4}$；$0.0081$ | |
| | $360\times96$ | 482 | $0.6959$ | $0.5001/0.4939$ | $3.17\times10^{-4}$；$0.0064$ | 外推 $M_{\max}=0.700$ |
| **跨声速** $M_{\mathrm{exit}}=0.675$ | $90\times24$ | 653 | $1.247$ | $0.6752/0.6375$ | $x_s=1.717$；$C_{p,\min}=-1.559$ | Favini：$0.670/0.615$；Ma：$x_s\approx1.72$、$C_{p,\min}\approx-1.9$ |
| | $180\times48$ | 748 | $1.344$ | $0.6752/0.6264$ | $x_s=1.708$；$-1.752$ | $C_p$ RMSE 下/上壁 $0.026/0.024$ |
| | $360\times96$ | 1,099 | $1.381$ | $0.6752/0.6182$ | $x_s=1.712$；$-1.823$ | $0.022/0.023$；外推 $M_{\max}=1.40$、$C_{p,\min}=-1.86$ |
| **超声速** $M_{\mathrm{in}}=1.4$ | $90\times24$ | 367 | $1.663$ | $1.663/1.250$ | 激波 $x=0.983,\,1.650,\,2.017,\,2.350$ | Mach RMSE 下/上壁 $0.019/0.010$；$C_p$ $0.020/0.014$ |
| | $180\times48$ | 663 | $1.676$ | $1.657/1.246$ | $0.992,\,1.642,\,2.008,\,2.325$ | $0.017/0.007$；$0.018/0.008$ |
| | $360\times96$ | 1,027 | $1.682$ | $1.651/1.244$ | $1.004,\,1.637,\,2.004,\,2.321$ | $0.018/0.010$；$0.016/0.007$ |

三个流态的物理机制与数值表现分析如下（图5.6—5.10 的等值线均为 $360\times96$ 网格结果）：

1. **亚声速鼓包（$M_{\mathrm{exit}}=0.5$，图5.6）**：无黏亚声速流动在理论上应关于鼓包中点 $x=1.5$ 前后对称、总压处处等于进口总压。三套网格的总压误差 $L_2$ 范数依次为 $1.27\times10^{-3}$、$6.23\times10^{-4}$、$3.17\times10^{-4}$，观测阶 $1.1$（外推极限约 $4\times10^{-5}$）；最大总压误差（$-1.0\%\sim+0.2\%$）集中在两个滞止拐角和壁面熵层。出口上壁 Mach 数 $0.5001$ 与进口 $0.4998$ 相等，对称误差随加密由 $0.0116$ 降至 $0.0064$，$M_{\max}$ 由 $0.6845$ 增至 $0.6959$（外推 $0.700$，观测阶 $1.0$；鼓包前后缘的拐角奇性限制了收敛阶）。图5.6 的等值线前后对称，总压误差等值线显示误差仅限于拐角和壁面薄层。
2. **跨声速鼓包（$M_{\mathrm{exit}}=0.675$，图5.7—5.8）**：气流在鼓包前半段跨越声速线形成局部超声速泡，并在 $x_s=1.71$ 处由一道正激波减速回亚声速（图5.7 中红线为 $M=1$）。出口下壁 Mach 数随加密 $0.6375\to0.6264\to0.6182$ 趋近 Favini 等的 $0.615$（细网格差 $0.003$），上壁 $0.6752$ 与等熵值 $0.675$ 吻合，即上壁流线无总压损失（文献 $0.670$，差 $0.005$）。下壁吸力峰 $C_{p,\min}$ 随加密由 $-1.56$ 增至 $-1.82$，Richardson 外推 $-1.86$，与 Ma 等图中的峰值（约 $-1.9$）一致；$M_{\max}$ 外推 $1.40$。壁面 $C_p$ 与 Ma 等的 RMS 差（排除激波和前后缘窗口）下壁由 $0.042$ 降至 $0.022$，上壁为 $0.027$、$0.024$、$0.023$，上壁不再随加密下降，应是文献读数与 $C_p$ 基准的系统偏差，未作进一步分析（图5.8）。激波后下壁 $C_p$ 由 $-1.79$（$x=1.70$）经 $2\sim3$ 个单元升到 $-0.46$（正激波关系给出 $-0.45$），之后单调上升（$-0.44,\,-0.40,\,-0.30$ 于 $x=1.76,\,1.81,\,1.83$），文献曲线在 $x=1.80$ 约为 $-0.29$。激波后压力回落为压升的 $0.9\%$、Mach 回升 $0.017$（最小二乘压力力加 Venkatakrishnan 限制器时分别为 $24\%$ 和 $0.13$），这一指标 `ringing_pressure`、`ringing_mach` 已列入验收条件（回落 $\le5\%$、Mach 回升 $\le0.03$）。压力修正方程（5.93e）中的迎风压力对流项使超声速泡内的压力方程保持双曲型，亚声速区则自然回到椭圆型。
3. **超声速鼓包（$M_{\mathrm{in}}=1.4$，图5.9—5.10）**：来流在鼓包前缘（$x=1.0$，壁面偏转角 $9.1^\circ$，接近 $M=1.4$ 的最大偏转角 $9.4^\circ$）诱发强斜激波，经圆弧面膨胀扇加速，斜激波在上壁 $x\approx1.64$ 反射并在下壁 $x\approx2.32$ 再次到达，后缘（$x=2.0$）再生成一道再压缩激波。三个激波位置 $x=1.004$（前缘）、$2.004$（后缘）、$2.321$（下壁反射）与 Ma 等 $C_p$ 曲线中的 $x\approx0.97{-}1.0$、$2.0$、$2.3$ 一致，上壁反射位置 $1.637$ 与 $1.6$ 左右的参考位置一致。壁面 Mach 数与 Djavareshkian 和 Farnak 的 TVD/UNO 曲线的 RMS 差为 $0.018$（下壁）和 $0.010$（上壁），$C_p$ 的 RMS 差为 $0.016$ 和 $0.007$，均小于数字化读数不确定度的数倍；下壁 Mach 数由前缘激波后的 $1.02$ 线性增至 $x=1.99$ 的 $1.68$（文献 $1.63$），上壁 Mach 数由 $1.4$ 降至反射激波后再线性升至出口 $1.65$（文献 $1.65$）。上壁反射区（马赫反射）的极值随网格加密继续变化：最小 Mach 数 $0.999\to0.905\to0.844$（外推 $0.73$）、最大壁面 $C_p$ $0.48\to0.59\to0.67$（外推 $0.81$），文献曲线的 $0.93$ 与 $0.62$ 落在本文 $90\times24$ 与 $360\times96$ 结果之间；最大 $C_p$ 与最小 Mach 数的参考值来自格式耗散未知的较粗网格，这一处差异因此不作为验收指标。消除激波后振荡后，这两个极值比最小二乘压力力的结果（最大 $C_p$ $0.84$、最小 Mach $0.75$）更接近文献，说明此前的偏离有一部分来自数值振荡。借助式（5.93g）的零梯度出流面密度修正，出口两侧保持超声速外推且无非物理反射；三套网格全部满足总焓守恒 $\le 1\times10^{-9}$ 与单元质量不平衡 $\le 7.1\times10^{-15}$。

![亚声速 10% 鼓包 $360\times96$ 网格等值线：马赫数（上）和总压误差（下）](../validation/figures/bump_subsonic_contours.svg)

![亚声速 10% 鼓包壁面马赫数的前后对称性与各层网格的最大总压误差](../validation/figures/bump_subsonic_wall.svg)

**图5.6** 亚声速无黏鼓包通道（$M_{\mathrm{exit}}=0.5$，$360\times96$ 网格）：上，Mach 数等值线（间隔 $0.02$）；下，总压误差 $(p_0/p_{0,\mathrm{in}}-1)\times10^3$ 等值线（间隔 $0.5$，理想流动为 $0$）；下图为三套网格的壁面 Mach 数（含按 $x=1.5$ 镜像的下壁曲线）和各列最大总压误差。

![跨声速 10% 鼓包 $360\times96$ 网格等值线：马赫数（上）和压力系数（下）](../validation/figures/bump_transonic_contours.svg)

**图5.7** 跨声速无黏鼓包通道（$M_{\mathrm{exit}}=0.675$，$360\times96$ 网格）：上，Mach 数等值线（间隔 $0.04$，红线为 $M=1$ 的声速线），可见鼓包上方的局部超声速泡与 $x\approx1.71$ 处的正激波；下，压力系数 $C_p$ 等值线（间隔 $0.1$，黑线 $C_p=0$）。

![跨声速 10% 鼓包壁面压力系数与马赫数及文献数据](../validation/figures/bump_transonic_wall.svg)

**图5.8** 跨声速鼓包壁面压力系数（左，坐标轴向下为吸力）和马赫数（右）：三套网格结果与 Ma 等（2008）的 $C_p$ 曲线（数字化点）对比。

![超声速 4% 鼓包 $360\times96$ 网格等值线：马赫数（上）和压力系数（下）](../validation/figures/bump_supersonic_contours.svg)

**图5.9** 超声速鼓包通道（$M_{\mathrm{in}}=1.4$，$360\times96$ 网格）：上，Mach 数等值线（间隔 $0.04$），清晰再现前缘斜激波、鼓包膨胀扇、上壁激波反射与后缘再压缩波；下，压力系数 $C_p$ 等值线（间隔 $0.05$，黑线 $C_p=0$）。

![超声速 4% 鼓包壁面马赫数与压力系数及文献数据](../validation/figures/bump_supersonic_wall.svg)

**图5.10** 超声速鼓包壁面马赫数（左，Djavareshkian 与 Farnak 2008 的数字化点）和压力系数（右，Ma 等 2008 的数字化点）与三套网格结果的对比；网格加密使激波变陡，上壁反射区的极值继续变化（文献为较粗网格结果）。

### 3.7.8 本章数值验证算例总览

本章全部 45 组基础流动、RANS 湍流、自然对流及全速域理想气体可压缩算例（均通过自动化验证 `make validate`、`make validate-turbulence`、`make validate-thermal` 与 `make validate-bump`）已按对应物理模型分布于各节，检索如下：

| 验证类别 | 算例数 | 所在章节与图表 | 核心验证目标与精度概况 |
|---|---:|---|---|
| 不可压缩层流（方腔 $Re=100/1000$、`backstep`、`cylinder`） | 16 | 第3.2.11节 | SIMPLEC 与 Rhie–Chow 的网格收敛研究：方腔 $Re=100/1000$（四边形与三角形）、Gartling 后台阶 $Re=800$、圆柱 $Re=40$；极值/再附长度/$C_d$ 与文献的误差随加密下降，最细网格 $C_d$ 差 $0.57\%$、$x_1$ 差 $0.78\%$ |
| RANS 湍流（平板与 90° 弯管，$k$–$\varepsilon$/SST） | 12 | 第3.4.3节（图5.1—5.3） | 平板 $C_f$ RMSE $3.5\%\text{–}6.9\%$、细网 SST $u^+$ RMSE $1.43\%$；弯管二维模型差异分析 |
| Boussinesq 自然对流（de Vahl Davis 方腔） | 3 | 第3.7.2节（图5.4） | $Ra=10^4$ 细网格 $\overline{Nu}$ 误差 $0.924\%$，$u_{\max}/v_{\max}$ 误差 $\le 0.32\%$ |
| 理想气体导热、闭口加热与亚声速收缩喷管 | 5 | 第3.7.6节（图5.5） | 导热/闭口加热误差 $\le 9.33\times10^{-11}$；细网喷管 $p$ $L_2=0.0228\%$、$H_0$ $L_2=7.79\times10^{-10}$ |
| 全速域圆弧鼓包（亚声速/跨声速/超声速，各三套网格） | 9 | 第3.7.7节（图5.6—5.10） | 单套压力基 SIMPLEC（Green–Gauss 压力力 + minmod）在 $360\times96$ 网格上捕捉 $x_s=1.71$ 的正激波（文献 $1.72$），激波后压力回落仅 $0.9\%$（最小二乘压力力 $23\%$），出口 Mach $0.6752/0.6182$（Favini 等 $0.670/0.615$），壁面 $C_p$ 与文献 RMS 差 $0.007$–$0.023$，单元质量不平衡 $\le 7.1\times10^{-15}$ |

## 本章小结

SIMPLE 通过“动量预测—压力修正—速度修正”的分离迭代实现压力—速度耦合。其核心近似是在速度修正中忽略邻点速度修正，并利用连续性方程把压力修正与质量残差联系起来。交错网格天然采用相邻压力构造界面压差；同位网格则需要 Rhie–Chow 动量插值抑制棋盘压力振荡。SIMPLEC 通过改进速度修正系数减轻邻点项省略的影响。

湍流计算可在同一分离框架中增加封闭方程。RANS 求解平均场并用模型表示全部湍流尺度，常用双方程模型包括 $k$–$\varepsilon$ 和 $k$–$\omega$；SST 结合两者优势并限制涡黏。LES 直接解析大尺度瞬态运动，只对亚格子应力建模，常用 Smagorinsky、动态 Smagorinsky 和 WALE 模型。

能量方程可作为另一个对流—扩散方程接入迭代。湍流热通量可用 SGDH、代数热通量模型或四方程模型封闭；在低、高或强变 $Pr$ 条件下，固定 $Pr_t$ 的可靠性需要特别检验。

热膨胀和可压缩性会改变连续性约束及压力方程。低速模型把密度物质导数作为源项，Boussinesq 近似只在浮力中保留小密度变化，真实密度模型则通过 $\rho'=\Psi p'$ 在压力方程中引入可压缩存储和压力对流项。

## 习题

1. 说明不可压缩流动中压力没有独立时间演化方程时，为什么仍能通过压力修正获得速度场。
2. 证明式（5.4）的交替压力扰动在某些中心差分压力梯度中不可见，并解释 $1$–$\delta$ 压差为何能抑制棋盘振荡。
3. 从式（5.6）和式（5.7）推导速度修正关系，并指出 SIMPLE 近似省略了哪一项。
4. 将式（5.12）代入二维离散连续性方程，完整推导式（5.14）—（5.17）。
5. 讨论全 Neumann 压力修正系统的奇异性。为什么固定一个压力参考值不影响不可压缩速度？
6. 比较普通线性插值与 Rhie–Chow 插值的界面速度，说明两者对交替压力场的响应有何不同。
7. 推导 SIMPLEC 的速度修正系数，并分析分母变小时可能出现的数值问题。
8. 对不可压缩 Navier–Stokes 方程进行雷诺平均，说明雷诺应力的来源及其六个独立分量。
9. 从 $\mu_t=C_\mu\rho k^2/\varepsilon$ 和 $\varepsilon=\beta^*k\omega$ 推导 $k$–$\omega$ 模型中的 $\mu_t=\rho k/\omega$。
10. 比较标准 $k$–$\varepsilon$、$k$–$\omega$ 和 SST 模型的近壁处理、自由流敏感性及分离流适用性。
11. 推导滤波动量方程中的亚格子应力，并说明它与 RANS 雷诺应力在物理意义上的差别。
12. 分析 Smagorinsky 模型在层流区域或壁面附近可能产生过大涡黏的原因，并比较动态模型和 WALE 的改进思路。
13. 将式（5.63）转换为温度形式，列出所需假设，并说明变 $c_p$ 时应如何修改。
14. 为什么固定 $Pr_t$ 的 SGDH 在低 $Pr$ 液态金属中可能失效？比较 SGDH 与四方程模型需要求解的未知量。
15. 从 $\rho=\rho(T)$ 的连续性方程推导式（5.75），并说明低速模型如何把该关系纳入压力修正。
16. 推导 Boussinesq 动量方程中的浮力项，并解释为什么大温差下该近似失效。
17. 从 $\rho=\rho(p,T)$ 出发推导真实密度压力方程中的存储项和压力对流项。
18. 设计一个可压缩 SIMPLE 算例的收敛检查表，至少包括质量、动量、能量、状态方程和界面流量一致性。

## 延伸阅读

1. Patankar, S. V. *Numerical Heat Transfer and Fluid Flow*. Hemisphere, 1980.
2. Rhie, C. M., and Chow, W. L. Numerical study of the turbulent flow past an airfoil with trailing edge separation. *AIAA Journal*, 1983, 21: 1525–1532.
3. Versteeg, H. K., and Malalasekera, W. *An Introduction to Computational Fluid Dynamics: The Finite Volume Method*. 2nd ed., Pearson, 2007.
4. Ferziger, J. H., and Perić, M. *Computational Methods for Fluid Dynamics*. 3rd ed., Springer, 2002.
5. Wilcox, D. C. *Turbulence Modeling for CFD*. 3rd ed., DCW Industries, 2006.
6. Menter, F. R. Two-equation eddy-viscosity turbulence models for engineering applications. *AIAA Journal*, 1994, 32: 1598–1605.
7. Pope, S. B. *Turbulent Flows*. Cambridge University Press, 2000.
8. Smagorinsky, J. General circulation experiments with the primitive equations. *Monthly Weather Review*, 1963, 91: 99–164.
9. Germano, M., Piomelli, U., Moin, P., and Cabot, W. H. A dynamic subgrid-scale eddy viscosity model. *Physics of Fluids A*, 1991, 3: 1760–1765.
10. de Vahl Davis, G. Natural convection of air in a square cavity: a bench mark numerical solution. *International Journal for Numerical Methods in Fluids*, 1983, 3: 249–264. [DOI: 10.1002/fld.1650030305](https://onlinelibrary.wiley.com/doi/10.1002/fld.1650030305)；基准值转载表可见 [Khanafer 等的开放文献](https://pmc.ncbi.nlm.nih.gov/articles/PMC3605369/)。
11. Evrard, F., and van Wachem, B. G. M. Conservative finite-volume framework and pressure-based algorithm for flows of incompressible, ideal-gas and real-gas fluids at all speeds. *Journal of Computational Physics*, 2020. [开放手稿](https://arxiv.org/abs/2002.10482)。
12. Krumov, K., Penkova, N., and Zlateva, P. CFD analysis of compressible flows through nozzles and diffusers. *U.P.B. Scientific Bulletin, Series D*, 2021, 83(2): 149–158. [全文](https://www.scientificbulletin.upb.ro/static/pdfs/full53d_123872.pdf)。
13. Economon, T. D. [Inviscid Bump in a Channel, SU2 Tutorial](https://su2code.github.io/tutorials/Inviscid_Bump/). 圆弧鼓包几何、滑移壁面与总温总压进口设置。
14. Kasturi Rangan, M. L. N. V., and Ghosh, S. A face-based immersed boundary method for compressible flows using a uniform interpolation stencil. *Frontiers in Mechanical Engineering*, 2022, 8: 903492. [开放全文](https://www.frontiersin.org/journals/mechanical-engineering/articles/10.3389/fmech.2022.903492/full)。跨声速鼓包及出口 Mach 数引用值。
15. Djavareshkian, M. H., and Farnak, M. Application of UNO scheme for steady and transient compressible flow in pressure-based method. *Journal of Applied Sciences*, 2008, 8: 3361–3370. [全文](https://scialert.net/fulltext/?doi=jas.2008.3361.3370)。超声速鼓包壁面 Mach 分布（图4a）。
16. Ma, Emad, and Chen. A local meshless method for solving compressible Euler equations. 2008. [全文](https://scialert.net/fulltext/?doi=srj.2008.1.16)。跨声速、超声速鼓包壁面压力系数（图8）。
17. Eidelman 等（1984）的跨声速圆弧鼓包算例（以等熵出口马赫数 $0.675$ 定义），见 [NPTEL 内流无黏流讲义（Lecture 6.2）](https://archive.nptel.ac.in/content/storage2/courses/112106061/Module_6/Lecture_6.2.pdf)。
