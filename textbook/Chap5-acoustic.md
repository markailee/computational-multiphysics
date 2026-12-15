# 第5章 声学方程的格点型有限体积离散与时间推进

声学计算要求同时控制幅值误差、相位误差和边界反射。与低速流动求解相比，声波传播对时间项、对流项和人工边界更加敏感：局部残差很小并不必然意味着远场声压准确，长时间推进中的微小数值色散也会逐渐积累为明显的相位差。

本章采用与第4.1—4.7节结构求解器一致的**节点中心中位对偶控制体有限体积法（vertex-centered median-dual FVM）**离散含平均流对流效应的声学波动方程。未知声压 $p'$ 存储在网格顶点（节点），介质背景密度 $\rho_0$、声速 $c_0$ 和马赫数矢量 $\mathbf M$ 存储在原始单元内；围绕每个顶点构造由相邻单元边中点与单元中心围成的中位对偶控制体 $\Omega_a$，在 $\Omega_a$ 上直接积分波动方程并利用高斯散度定理将空间二阶算子转化为对偶控制体边界上的声学通量，同时借用原始单元的 $P_1/Q_1$ 形函数重构对偶面处的声压梯度。需要特别辨析的是：**取消对偶控制体、直接在原始单元上以共享节点形函数加权并分部积分的算法在数学上是 $P_1/Q_1$ Galerkin 有限元法（FEM），而非有限体积法**；本章将其作为独立对照格式，阐明两者的数学差异与特殊等价条件。内容依次包括控制方程与对偶网格、节点控制体空间离散、显式与 Newmark 时间积分及频域形式、边界条件、声源项、稳定性、数值色散和程序验证。节号按本章重排；时间积分与边界条件两部分的公式编号（5.239—5.258）已随章节顺序调整。

本章用 $p'$ 表示声学扰动压力，用 $\mathbf M=\mathbf u_0/c_0$ 表示背景马赫数矢量；为避免混淆，离散质量、阻尼和刚度矩阵分别记为 $\mathsf M$、$\mathsf C$ 和 $\mathsf K$。

## 5.1 声学控制方程与离散变量

### 5.1.1 含平均流的声学波动方程

在小振幅扰动、平均流场已知且熵波和涡波影响可按模型假设处理的条件下，对流声学波动方程可写成统一形式：

$$
\frac1{\rho_0c_0^2}\frac{\partial^2p'}{\partial t^2}
=\nabla\cdot\left(\frac1{\rho_0}\nabla p'\right)
-\frac2{\rho_0c_0}\frac{\partial(\mathbf M\cdot\nabla p')}{\partial t}
-\frac1{\rho_0}\mathbf M\cdot\nabla(\mathbf M\cdot\nabla p').
\tag{5.227}
$$

其中 $\rho_0$ 和 $c_0$ 为背景密度与声速，$\mathbf u_0$ 为平均流速度，且

$$
\mathbf M=\frac{\mathbf u_0}{c_0}
=(M_x,M_y,M_z).
\tag{5.228}
$$

右端第一项表示静止介质中的扩散型声学算子，第二项是混合空间—时间导数，第三项对应平均流引起的二阶对流修正。静止介质中 $\mathbf M=0$，方程退化为经典波动方程。

下面从线性化 Euler 方程推导式（5.227）。推导的关键是先消去扰动速度，得到沿平均流物质导数表示的波动方程，再展开二阶物质导数。严格的消元和求导交换针对局部均匀、定常平均流；空间变系数背景的处理见本步末的适用性说明。

**第一步：变量分解与基本假设。** 将瞬时变量分解为平均量与声学扰动量：

$$
p=p_0+p',\qquad
\rho=\rho_0+\rho',\qquad
\mathbf u=\mathbf u_0+\mathbf u'.
$$

假设流体无黏，忽略黏热耗散和外力；声学扰动等熵，不单独求解熵波；扰动振幅足够小，可忽略二阶及以上扰动项。等熵关系给出

$$
p'=c_0^2\rho',\qquad
c_0^2=\left(\frac{\partial p}{\partial\rho}\right)_s.
$$

定义沿平均流的物质导数算子

$$
\mathcal D_0=\frac{\partial}{\partial t}
+\mathbf u_0\cdot\nabla,
\qquad
\mathcal D_0^2p'=\mathcal D_0(\mathcal D_0p').
$$

**第二步：线性化连续方程。** 无黏可压缩流的连续方程为

$$
\frac{\partial\rho}{\partial t}
+\nabla\cdot(\rho\mathbf u)=0.
$$

代入变量分解，扣除平均场连续方程，并忽略二阶项 $\nabla\cdot(\rho'\mathbf u')$，得到

$$
\frac{\partial\rho'}{\partial t}
+\nabla\cdot(\rho_0\mathbf u'+\rho'\mathbf u_0)=0.
$$

对于局部均匀、定常平均流，展开上式可得

$$
\frac{\partial\rho'}{\partial t}
+\mathbf u_0\cdot\nabla\rho'
+\rho_0\nabla\cdot\mathbf u'=0,
$$

即

$$
\mathcal D_0\rho'+\rho_0\nabla\cdot\mathbf u'=0.
$$

利用 $\rho'=p'/c_0^2$，再除以 $\rho_0$，得到

$$
\frac1{\rho_0c_0^2}\mathcal D_0p'
+\nabla\cdot\mathbf u'=0.
$$

**第三步：线性化动量方程。** 忽略黏性力后的动量方程为

$$
\rho\left(
\frac{\partial\mathbf u}{\partial t}
+(\mathbf u\cdot\nabla)\mathbf u
\right)=-\nabla p.
$$

代入变量分解，扣除平均场方程并忽略二阶扰动项。对于均匀平均流，$\nabla\mathbf u_0=0$，于是

$$
\rho_0\left(
\frac{\partial\mathbf u'}{\partial t}
+(\mathbf u_0\cdot\nabla)\mathbf u'
\right)=-\nabla p',
$$

即

$$
\rho_0\mathcal D_0\mathbf u'=-\nabla p',
\qquad
\mathcal D_0\mathbf u'=-\frac1{\rho_0}\nabla p'.
$$

**第四步：消去扰动速度。** 对线性化连续方程的压力形式作用一次 $\mathcal D_0$：

$$
\frac1{\rho_0c_0^2}\mathcal D_0^2p'
+\mathcal D_0(\nabla\cdot\mathbf u')=0.
$$

在局部常系数、均匀平均流条件下，物质导数与空间散度可以交换：

$$
\mathcal D_0(\nabla\cdot\mathbf u')
=\nabla\cdot(\mathcal D_0\mathbf u').
$$

代入线性化动量方程，得到

$$
\frac1{\rho_0c_0^2}\mathcal D_0^2p'
-\nabla\cdot\left(\frac1{\rho_0}\nabla p'\right)=0,
$$

即紧凑的对流波动方程

$$
\frac1{\rho_0c_0^2}\mathcal D_0^2p'
=\nabla\cdot\left(\frac1{\rho_0}\nabla p'\right).
$$

**第五步：展开二阶物质导数。** 由 $\mathcal D_0$ 的定义，

$$
\begin{aligned}
\mathcal D_0^2p'
&=\left(\frac{\partial}{\partial t}
+\mathbf u_0\cdot\nabla\right)
\left(\frac{\partial p'}{\partial t}
+\mathbf u_0\cdot\nabla p'\right)\\
&=\frac{\partial^2p'}{\partial t^2}
+\frac{\partial}{\partial t}(\mathbf u_0\cdot\nabla p')
+\mathbf u_0\cdot\nabla\left(\frac{\partial p'}{\partial t}\right)
+\mathbf u_0\cdot\nabla(\mathbf u_0\cdot\nabla p').
\end{aligned}
$$

因为 $\mathbf u_0$ 定常且局部均匀，第二项与第三项相等，所以

$$
\mathcal D_0^2p'
=\frac{\partial^2p'}{\partial t^2}
+2\mathbf u_0\cdot\nabla\left(\frac{\partial p'}{\partial t}\right)
+\mathbf u_0\cdot\nabla(\mathbf u_0\cdot\nabla p').
$$

因此，平均流同时产生一个混合空间—时间导数项和一个二阶空间导数修正项。

**第六步：用背景马赫数矢量表示。** 利用 $\mathbf u_0=c_0\mathbf M$，并在局部单元内把 $c_0$ 和 $\mathbf M$ 视为常数，有

$$
\mathbf u_0\cdot\nabla\left(\frac{\partial p'}{\partial t}\right)
=c_0\frac{\partial}{\partial t}(\mathbf M\cdot\nabla p')
$$

以及

$$
\begin{aligned}
\mathbf u_0\cdot\nabla(\mathbf u_0\cdot\nabla p')
&=c_0\mathbf M\cdot\nabla
\left(c_0\mathbf M\cdot\nabla p'\right)\\
&=c_0^2\mathbf M\cdot\nabla(\mathbf M\cdot\nabla p').
\end{aligned}
$$

代回第四步的对流波动方程，得到

$$
\begin{aligned}
&\frac1{\rho_0c_0^2}\frac{\partial^2p'}{\partial t^2}
+\frac2{\rho_0c_0}\frac{\partial(\mathbf M\cdot\nabla p')}{\partial t}
+\frac1{\rho_0}\mathbf M\cdot\nabla(\mathbf M\cdot\nabla p')\\
&\qquad=\nabla\cdot\left(\frac1{\rho_0}\nabla p'\right).
\end{aligned}
$$

将混合导数项和二阶对流项移到右端，即得式（5.227）。

**第七步：静止介质与平面波检验。** 当 $\mathbf M=0$ 时，式（5.227）退化为

$$
\frac1{\rho_0c_0^2}p'_{tt}
=\nabla\cdot\left(\frac1{\rho_0}\nabla p'\right),
$$

对均匀介质进一步化为 $p'_{tt}=c_0^2\nabla^2p'$。对于均匀平均流中的平面波

$$
p'=\widehat p\,e^{\mathrm i(\mathbf k\cdot\mathbf x-\omega t)},
$$

第四步的对流波动方程给出频散关系

$$
(\omega-\mathbf u_0\cdot\mathbf k)^2=c_0^2|\mathbf k|^2,
\qquad
\omega=\mathbf u_0\cdot\mathbf k\pm c_0|\mathbf k|.
$$

这表明声波传播由介质中的声速和平均流携带速度共同决定，也验证了混合导数项和二阶对流项的符号。

式（5.227）不是任意可压缩流动的替代品。若平均流非均匀，完整的线性化动量方程还包含 $\rho_0(\mathbf u'\cdot\nabla)\mathbf u_0$ 和 $\rho'(\mathbf u_0\cdot\nabla)\mathbf u_0$，连续方程也包含 $\mathbf u'\cdot\nabla\rho_0$ 和 $\rho'\nabla\cdot\mathbf u_0$；若 $\rho_0$、$c_0$ 和 $\mathbf M$ 随空间变化，交换求导以及展开 $\mathbf u_0=c_0\mathbf M$ 时还会出现额外的系数梯度项。大振幅、强非均匀平均流、显著黏热效应或激波问题因此需要更完整的控制方程。即使在本章模型范围内，也应明确平均场是否定常、是否满足相应的连续方程，以及各项空间变系数在离散中的处理方式。

### 5.1.2 对流项的张量形式

若 $\mathbf M$ 在单元内为常数，或更一般地满足 $\nabla\cdot\mathbf M=0$，则纯空间算子满足

$$
\mathbf M\cdot\nabla(\mathbf M\cdot\nabla p')
=\nabla\cdot[(\mathbf M\otimes\mathbf M)\nabla p'],
\qquad
\mathbf M\otimes\mathbf M=
\begin{bmatrix}
M_x^2&M_xM_y&M_xM_z\\
M_yM_x&M_y^2&M_yM_z\\
M_zM_x&M_zM_y&M_z^2
\end{bmatrix}.
\tag{5.229}
$$

在单元内 $\rho_0$ 也为常数时，式（5.227）可写成较紧凑的局部形式：

$$
\frac1{\rho_0c_0^2}p'_{tt}
=\nabla\cdot\left(\frac1{\rho_0}\mathsf A\nabla p'\right)
-\frac2{\rho_0c_0}\frac{\partial(\mathbf M\cdot\nabla p')}{\partial t},
\qquad
\mathsf A=\mathsf I-\mathbf M\otimes\mathbf M.
\tag{5.230}
$$

矩阵 $\mathsf A$ 的特征值为 $1$、$1$ 和 $1-|\mathbf M|^2$。亚声速背景流 $|\mathbf M|<1$ 时它为正定矩阵；接近声速时，沿平均流方向的有效扩散趋近于零，离散和边界处理更加敏感。若 $\nabla\cdot\mathbf M\ne0$，直接使用式（5.230）会遗漏平均流散度相关项；若 $\rho_0$ 变化，把 $\rho_0^{-1}$ 移入散度也会产生额外梯度项。这些情况下应回到式（5.227）离散，或完整展开所有变系数项。

### 5.1.3 变量存储、对偶控制体与声压插值

采用节点中心中位对偶有限体积离散时，存在相互配合的两套几何对象：

1. **原始网格单元 $\Omega_e$**：存储背景介质参数 $\rho_{0e}$、$c_{0e}$ 和 $\mathbf M_e$，并利用顶点形函数 $N_a(\mathbf x)$ 对单元内声压及其梯度进行插值；
2. **节点中位对偶控制体 $\Omega_a$**：围绕网格节点 $a$，依次连接共享节点 $a$ 的各相邻单元的边中点与单元中心（三维中为边中点、面中心与单元中心）构成闭合多边形（或多面体）控制体 $\Omega_a=\bigcup_{e\in\mathcal E_a}\Omega_{a,e}$，其内部对偶边界记为 $\Gamma_{a,e}$，真实物理边界段记为 $\Gamma_{a,b}$。

在变量布置上：

- 声压扰动 $p'_a(t)$ 存储在网格节点上，相邻单元在公共边上共享顶点，因此由线性三角形或双线性四边形形函数重构的声压场天然满足 $C^0$ 连续；
- 背景密度 $\rho_{0e}$、声速 $c_{0e}$ 和马赫数 $\mathbf M_e$ 存储在原始单元内，可自然描述分片非均匀介质或从流场单元中心插值得到的背景流场；
- 离散方程直接在每个节点控制体 $\Omega_a$ 上执行体积分与边界通量平衡，每条内部对偶面由相邻两节点共享且外法向相反，从而在离散层面严格满足局部通量守恒。

单元内声压插值为

$$
p'_e(\mathbf x,t)=\sum_{a=1}^{n_e}N_a(\mathbf x)p'_a(t),
\qquad
\nabla p'_e=\sum_{a=1}^{n_e}p'_a\nabla N_a,
\tag{5.231}
$$

形函数及其雅可比变换与第4.2节相同。三节点三角形和四节点四面体给出常声压梯度，四边形、六面体和三棱柱的梯度随空间位置变化，需要在对偶面中点（或高阶面高斯点）及子控制体质心处通过等参逆映射或参考坐标重新计算。

单位分解条件 $\sum_aN_a=1$ 保证常声压场的梯度为零。对每个单元检查子控制体面积闭合 $\sum_{a\in\mathcal N_e}|\Omega_{a,e}|=|\Omega_e|$、闭合对偶边界有向面积和为零 $\sum_{s\subset\partial\Omega_a}\mathbf A_s=\mathbf 0$ 以及 $\sum_a\nabla N_a=\mathbf 0$，可以在声学计算前发现节点方向、雅可比转置和单元畸变等错误。

## 5.2 节点中心中位对偶有限体积空间离散

### 5.2.1 对偶控制体积分与集中声学质量

本节的目标是把偏微分方程（5.230）化为每个节点上的一个常微分方程。推导分为六步：划分控制体 → 在控制体上积分 → 用高斯定理把二阶算子化为面通量 → 时间项集中到节点 → 面通量与混合项用形函数表示 → 逐单元装配。

#### (1) 对偶控制体的几何构造

考虑二维原始单元 $\Omega_e$，其顶点按逆时针编号。对单元内的局部节点 $a$，记 $a+1$、$a-1$ 为它的下一个和上一个顶点（下标循环），并定义

$$
\mathbf m_{a+}=\frac{\mathbf x_a+\mathbf x_{a+1}}2,
\qquad
\mathbf m_{a-}=\frac{\mathbf x_a+\mathbf x_{a-1}}2,
\qquad
\mathbf x_c=\frac1{A_e}\int_{\Omega_e}\mathbf x\,\mathrm d\Omega,
$$

其中 $\mathbf x_c$ 是单元的面积形心。四点 $(\mathbf x_a,\mathbf m_{a+},\mathbf x_c,\mathbf m_{a-})$ 依次相连，围成单元 $e$ 分给节点 $a$ 的**子控制体** $\Omega_{a,e}$。节点 $a$ 的控制体由它周围所有子控制体拼成：

$$
\Omega_a=\bigcup_{e\in\mathcal E_a}\Omega_{a,e},
\qquad
\Omega_e=\bigcup_{a\in\mathcal N_e}\Omega_{a,e}.
$$

两个等式分别对应“按节点看”和“按单元看”（图5.2-1）。控制体之间互不重叠且铺满整个计算域。前者是离散方程成立的区域，后者是程序装配时的循环顺序。三角形、四边形可以混合使用，构造方法不变。

![节点中心中位对偶控制体的构造](figures/chap5/fvm-01-dual-control-volume.svg)

**图5.2-1** 节点中心中位对偶控制体。(a) 节点 $a$ 周围四边形与三角形混合网格上的控制体；(b) 单个原始单元划分为与顶点数相同的子控制体。

#### (2) 控制体上的积分平衡

在式（5.230）右端加入体积声源 $\mathcal S$（其来源与离散见第5.5节），并把所有项整理为

$$
\frac1{\rho_0c_0^2}\frac{\partial^2p'}{\partial t^2}
+\frac2{\rho_0c_0}\mathbf M\cdot\nabla\frac{\partial p'}{\partial t}
-\nabla\cdot\mathbf F
=\mathcal S,
\qquad
\mathbf F=\frac1{\rho_0}\mathsf A\nabla p'.
$$

$\mathbf F$ 称为声学通量矢量。有限体积法取权函数

$$
w_a(\mathbf x)=
\begin{cases}
1,&\mathbf x\in\Omega_a,\\
0,&\mathbf x\notin\Omega_a,
\end{cases}
$$

即直接在 $\Omega_a$ 上积分。由于 $\rho_0$、$c_0$、$\mathbf M$ 在单元间可以跳变，积分必须先按子控制体拆开，保证每一块内部的系数为常数：

$$
\sum_{e\in\mathcal E_a}\int_{\Omega_{a,e}}
\left(
\frac1{\rho_{0e}c_{0e}^2}\frac{\partial^2p'}{\partial t^2}
+\frac2{\rho_{0e}c_{0e}}\mathbf M_e\cdot\nabla\frac{\partial p'}{\partial t}
-\nabla\cdot\mathbf F_e
-\mathcal S
\right)\mathrm d\Omega=0.
\tag{5.232a}
$$

#### (3) 高斯散度定理与内部半边的抵消

对每个子控制体分别使用高斯散度定理：

$$
\int_{\Omega_{a,e}}\nabla\cdot\mathbf F_e\,\mathrm d\Omega
=\oint_{\partial\Omega_{a,e}}\mathbf F_e\cdot\mathbf n\,\mathrm d\Gamma .
$$

$\partial\Omega_{a,e}$ 由两类线段组成（图5.2-2）：

$$
\partial\Omega_{a,e}
=\underbrace{[\mathbf x_a,\mathbf m_{a+}]\cup[\mathbf m_{a-},\mathbf x_a]}_{\text{沿原始单元边的两条半边}}
\;\cup\;
\underbrace{[\mathbf m_{a+},\mathbf x_c]\cup[\mathbf x_c,\mathbf m_{a-}]}_{\Gamma_{a,e}=s_1\cup s_2}.
\tag{5.232b}
$$

![子控制体的边界分解与有向面积矢量](figures/chap5/fvm-02-subvolume-area-vector.svg)

**图5.2-2** 子控制体 $\Omega_{a,e}$ 的逆时针边界：两段内部对偶面 $s_1$、$s_2$ 及其外法向有向面积矢量，和两条沿原始单元边的半边。

对内部节点，每条半边被相邻的两个单元 $e_1$、$e_2$ 共用，两侧外法向相反（$\mathbf n_{e_2}=-\mathbf n_{e_1}$）。静止介质中精确解在单元界面上满足法向通量连续（见第5.2.6节）；含背景流时，分片常数背景近似下同样要求 $\mathbf F\cdot\mathbf n$ 跨界面连续。因此

$$
\int_{h}\mathbf F_{e_1}\cdot\mathbf n_{e_1}\,\mathrm d\Gamma
+\int_{h}\mathbf F_{e_2}\cdot\mathbf n_{e_2}\,\mathrm d\Gamma=0,
$$

求和后所有内部半边的贡献消失（图5.2-3b），只剩内部对偶面 $\Gamma_{a,e}$ 和位于物理边界上的半边 $\Gamma_{a,b}$。需要注意，$C^0$ 插值的梯度在单元界面上并不连续，离散时并非“先计算两侧半边通量再相减”，而是直接把上述连续性条件代入平衡式，不再计算内部半边。

![对偶面通量守恒与单元界面半边通量抵消](figures/chap5/fvm-03-flux-cancellation.svg)

**图5.2-3** 两类抵消。(a) 同一单元内相邻节点共享对偶面，通量大小相等、符号相反；(b) 同一节点在相邻单元上的半边通量因界面法向通量连续而抵消。

于是得到节点控制体上的积分平衡式：

$$
\begin{aligned}
&\int_{\Omega_a}\frac1{\rho_0c_0^2}\frac{\partial^2p'}{\partial t^2}\,\mathrm d\Omega
+\int_{\Omega_a}\frac2{\rho_0c_0}\frac{\partial(\mathbf M\cdot\nabla p')}{\partial t}\,\mathrm d\Omega
-\int_{\partial\Omega_a}\frac1{\rho_0}(\mathsf A\nabla p')\cdot\mathbf n\,\mathrm d\Gamma\\
&\qquad=\int_{\Omega_a}\mathcal S\,\mathrm d\Omega,
\end{aligned}
\tag{5.232}
$$

其中 $\partial\Omega_a=\left(\bigcup_{e\in\mathcal E_a}\Gamma_{a,e}\right)\cup\Gamma_{a,b}$。到此为止尚未引入任何数值近似：时间项与源项按控制体体积积分，空间二阶算子则降为控制体边界上的一阶导数通量。

#### (4) 时间项的集中化

在时间项中用节点值代替控制体内的分布，$\partial^2p'/\partial t^2\approx\ddot p'_a$，则

$$
\int_{\Omega_a}\frac1{\rho_0c_0^2}\frac{\partial^2p'}{\partial t^2}\,\mathrm d\Omega
\approx
\ddot p'_a\sum_{e\in\mathcal E_a}\frac{|\Omega_{a,e}|}{\rho_{0e}c_{0e}^2}
=g_a\ddot p'_a .
$$

由此得到对角的集中声学质量：

$$
\boxed{
g_a=\sum_{e\in\mathcal E_a}g_a^e,
\qquad
g_a^e=\frac{|\Omega_{a,e}|}{\rho_{0e}c_{0e}^2}
}
\tag{5.233}
$$

这一近似的误差可由 Taylor 展开看出：

$$
\int_{\Omega_a}\phi\,\mathrm d\Omega
=V_a\phi_a
+\nabla\phi_a\cdot\int_{\Omega_a}(\mathbf x-\mathbf x_a)\,\mathrm d\Omega
+\cdots,
\qquad
V_a=\sum_{e\in\mathcal E_a}|\Omega_{a,e}|.
$$

当控制体形心与节点重合（如均匀网格的内部节点）时一阶矩为零，相对误差为 $O(h^2)$；一般网格上的局部相对误差为 $O(h)$，整体解的收敛阶应由网格加密试验确认（见图5.40）。

子控制体面积由四点多边形的鞋带公式计算。令 $(\mathbf v_1,\mathbf v_2,\mathbf v_3,\mathbf v_4)=(\mathbf x_a,\mathbf m_{a+},\mathbf x_c,\mathbf m_{a-})$，$\mathbf v_5=\mathbf v_1$，则

$$
|\Omega_{a,e}|=\frac12\sum_{k=1}^4
\left(x_ky_{k+1}-x_{k+1}y_k\right).
\tag{5.233a}
$$

所得 $V_a$ 满足 $\sum_aV_a=|\Omega|$。对三角形，形心与三边中点的连线把单元分成三块等面积区域，$|\Omega_{a,e}|=A_e/3$；对矩形和平行四边形有 $|\Omega_{a,e}|=A_e/4$；对一般畸变四边形必须用式（5.233a）计算，不能简单取 $A_e/4$。

### 5.2.2 内部对偶面通量与张量刚度矩阵

将边界通量项拆分为内部对偶面 $\Gamma_{a,e}$ 与真实物理边界 $\Gamma_{a,b}$：

$$
-\int_{\partial\Omega_a}\frac1{\rho_0}(\mathsf A\nabla p')\cdot\mathbf n\,\mathrm d\Gamma
=-\sum_{e\in\mathcal E_a}\int_{\Gamma_{a,e}}\frac1{\rho_{0e}}(\mathsf A_e\nabla p'_e)\cdot\mathbf n\,\mathrm d\Gamma
-\int_{\Gamma_{a,b}}q_n\,\mathrm d\Gamma,
$$

其中自然边界声学通量定义为

$$
q_n=\frac1{\rho_0}(\mathsf A\nabla p')\cdot\mathbf n.
\tag{5.234}
$$

内部部分按下面四步离散。

#### (1) 对偶面的有向面积矢量

设线段 $s$ 沿控制体边界的逆时针方向从 $\mathbf x_1$ 走到 $\mathbf x_2$，切向量为 $(\Delta x_s,\Delta y_s)=\mathbf x_2-\mathbf x_1$。逆时针区域的外法向由切向顺时针旋转 $90^\circ$ 得到，因此

$$
\mathbf A_s=\int_s\mathbf n\,\mathrm d\Gamma
=(\Delta y_s,\,-\Delta x_s),
\qquad
|\mathbf A_s|=\text{线段长度}.
\tag{5.235a}
$$

两段对偶面分别为

$$
s_1:\ \mathbf m_{a+}\to\mathbf x_c,
\qquad
s_2:\ \mathbf x_c\to\mathbf m_{a-},
\qquad
\mathbf x_s=\tfrac12(\mathbf x_1+\mathbf x_2).
$$

厚度取单位值；若厚度为 $H$，面积矢量和控制体体积同乘 $H$。

#### (2) 面积分的中点求积

每段用一个中点作数值积分：

$$
\int_{\Gamma_{a,e}}\mathbf F_e\cdot\mathbf n\,\mathrm d\Gamma
\approx\sum_{s\in\{s_1,s_2\}}
\frac1{\rho_{0e}}\bigl[\mathsf A_e\nabla p'_h(\mathbf x_s)\bigr]\cdot\mathbf A_s .
\tag{5.235b}
$$

线性三角形的梯度为常数，该式是精确的；平行四边形上 $Q_1$ 梯度沿直线段线性变化，中点公式同样精确；一般四边形上为二阶近似。

#### (3) 用形函数表示通量

代入 $\nabla p'_h=\sum_bp'_b\nabla N_b$，通量成为单元节点值的线性组合。注意到式（5.232）中通量项带负号，得单元 $e$ 对整体声学正刚度矩阵 $\mathsf K$ 的贡献块：

$$
\boxed{
K_{ab}^e
=-\int_{\Gamma_{a,e}}\frac1{\rho_{0e}}(\mathsf A_e\nabla N_b)\cdot\mathbf n\,\mathrm d\Gamma
\approx-\sum_{s\subset\Gamma_{a,e}}\frac1{\rho_{0e}}(\mathsf A_e\nabla N_b(\mathbf x_{s}))\cdot\mathbf A_s,
\qquad
\mathsf A_e=\mathsf I-\mathbf M_e\otimes\mathbf M_e
}
\tag{5.235}
$$

程序中不必显式构造张量 $\mathsf A_e$，利用 $\mathsf A_e\nabla N_b=\nabla N_b-\mathbf M_e(\mathbf M_e\cdot\nabla N_b)$ 即可写成

$$
K_{ab}^e\approx-\frac1{\rho_{0e}}\sum_{s}
\left[
\nabla N_b\cdot\mathbf A_s
-(\mathbf M_e\cdot\nabla N_b)(\mathbf M_e\cdot\mathbf A_s)
\right]_{\mathbf x_s}.
$$

第一项是静止介质扩散项，第二项是平均流二阶马赫数修正，$M_xM_y$ 等交叉导数已自动包含在内。

#### (4) 对偶面积分点处的梯度

三节点三角形的梯度为常数（下标按 $a,a+1,a+2$ 循环）：

$$
\nabla N_a=\frac1{2A_e}
\begin{bmatrix}
y_{a+1}-y_{a+2}\\
x_{a+2}-x_{a+1}
\end{bmatrix}.
$$

四边形的梯度随位置变化。形函数定义在参考单元上，$N_b=\tfrac14(1+\xi_b\xi)(1+\eta_b\eta)$，而积分点 $\mathbf x_s$ 给定在物理单元上，因此先用 Newton 迭代反解参考坐标 $\boldsymbol\xi_s$（图5.2-4），再做梯度变换：

$$
\boldsymbol\xi^{k+1}
=\boldsymbol\xi^{k}+\mathsf J^{-1}(\boldsymbol\xi^{k})
\left[\mathbf x_s-\mathbf x(\boldsymbol\xi^{k})\right],
\qquad
\nabla N_b=\mathsf J^{-\mathrm T}\nabla_{\boldsymbol\xi}N_b,
\qquad
\mathsf J=\frac{\partial\mathbf x}{\partial\boldsymbol\xi}.
\tag{5.235c}
$$

其中 $\mathbf x(\boldsymbol\xi)=\sum_bN_b(\boldsymbol\xi)\mathbf x_b$。一般四边形上不能假定 $\mathbf x_s$ 对应 $\xi$ 或 $\eta$ 等于 $0$ 或 $\pm\tfrac12$ 的固定参考点。

![四边形对偶面积分点的等参逆映射](figures/chap5/fvm-04-isoparametric-mapping.svg)

**图5.2-4** 对偶面中点在物理单元上给定，经等参逆映射得到参考坐标后计算形函数梯度。

#### 单元算例：正方形单元

取正方形单元，$\rho_{0e}=1$、$\mathbf M_e=\mathbf 0$，节点按 $(0,0)$、$(h,0)$、$(h,h)$、$(0,h)$ 编号。对节点 $1$，有 $\mathbf A_{s_1}=(h/2,0)$、$\mathbf A_{s_2}=(0,h/2)$。两段中点处的梯度代入式（5.235）：

| 贡献 | $b=1$ | $b=2$ | $b=3$ | $b=4$ |
|---|---:|---:|---:|---:|
| $s_1$，$\mathbf x_{s_1}=(h/2,h/4)$ | $3/8$ | $-3/8$ | $-1/8$ | $1/8$ |
| $s_2$，$\mathbf x_{s_2}=(h/4,h/2)$ | $3/8$ | $1/8$ | $-1/8$ | $-3/8$ |
| $K_{1b}^e$ | $3/4$ | $-1/4$ | $-1/4$ | $-1/4$ |

行和为零，说明常声压不产生通量。二维情况下该结果与 $h$ 无关。

#### 两个代数性质

1. **行和为零**：由 $\sum_b\nabla N_b=\mathbf 0$ 得 $\sum_bK_{ab}^e=0$，均匀声压场保持不变。
2. **列和为零**：单元内每条对偶面段同时属于两个相邻节点，且 $\mathbf A_{s,a'}=-\mathbf A_{s,a}$。因此在同一点 $\mathbf x_s$ 计算梯度时，从控制体 $a$ 流出的通量恰好等于流入控制体 $a'$ 的通量（图5.2-3a），即 $\sum_aK_{ab}^e=0$。对所有控制体求和时内部通量两两相消，整个计算域的收支只由物理边界通量和声源决定。这就是节点中心有限体积法的**局部通量守恒**。

### 5.2.3 对偶子控制体混合时间—空间矩阵

式（5.232）中的混合导数项是体积分，在子控制体 $\Omega_{a,e}$ 上计算。单元内 $\mathbf M_e$ 为常数且网格不随时间变化，时间导数只作用在节点值上：

$$
\mathbf M_e\cdot\nabla\frac{\partial p'_h}{\partial t}
=\sum_{b\in\mathcal N_e}\left(\mathbf M_e\cdot\nabla N_b\right)\dot p'_b .
$$

两端在 $\Omega_{a,e}$ 上积分并取单点求积，得对流混合矩阵块：

$$
\boxed{
C_{ab}^{e,\mathrm{conv}}
=\int_{\Omega_{a,e}}\frac2{\rho_{0e}c_{0e}}\mathbf M_e\cdot\nabla N_b\,\mathrm d\Omega
\approx\frac{2|\Omega_{a,e}|}{\rho_{0e}c_{0e}}\mathbf M_e\cdot\nabla N_b(\mathbf x_{a,e}^*)
}
\tag{5.236}
$$

其中 $\mathbf x_{a,e}^*$ 是子控制体 $\Omega_{a,e}$ 的质心。三角形的梯度为常数，上式精确；一般畸变四边形应取子控制体质心（同样经式（5.235c）反解）或对子控制体作数值求积，比盲目使用整单元中心更精确。与刚度矩阵类似，$\sum_bC_{ab}^{e,\mathrm{conv}}=0$。该项只作用在 $\dot{\mathbf p}$ 上并装配至 $\mathsf C\dot{\mathbf p}$ 中。一般情况下 $\mathsf C^{\mathrm{conv}}$ 非对称，在周期或齐次边界下主要表现对流输运色散而非物理能量耗散，因此不能与吸收边界阻尼混为一谈。

### 5.2.4 物理边界通量与整体矩阵系统

#### (1) 边界半边上的通量

当节点 $a$ 位于物理边界时，式（5.232b）中落在边界上的半边没有相邻单元与之抵消，构成 $\Gamma_{a,b}$。对二维网格的每一条真实边界边 $f$（两端节点为 $a_0,a_1$，边长为 $A_f$，单位外法向为 $\mathbf n_f$），边中点将它等分为两段，分别归属两个端点的控制体，因此每个端点分得的边界长度为 $A_f/2$（图5.2-5）。取边上通量为常数，有

$$
\int_{\Gamma_{a,b}}q_n\,\mathrm d\Gamma
=\sum_{f\ni a}\int_{\Gamma_{a,f}}q_n\,\mathrm d\Gamma
\approx\sum_{f\ni a}\frac{A_f}{2}\,q_{n,f}.
\tag{5.237}
$$

![物理边界节点控制体与半边长通量](figures/chap5/fvm-05-boundary-half-edge.svg)

**图5.2-5** 边界节点的控制体：内部对偶面通量进入刚度矩阵，两条边界半边上的 $q_n$ 按边界条件处理。

#### (2) 节点离散方程

把式（5.233）、（5.235）、（5.236）和（5.237）代入式（5.232），得到节点 $a$ 的离散平衡方程：

$$
g_a\ddot p'_a
+\sum_{e\in\mathcal E_a}\sum_{b\in\mathcal N_e}
\left(C_{ab}^{e,\mathrm{conv}}\dot p'_b+K_{ab}^ep'_b\right)
=\int_{\Omega_a}\mathcal S\,\mathrm d\Omega
+\sum_{f\ni a}\frac{A_f}{2}q_{n,f}.
\tag{5.237a}
$$

硬壁边界直接满足 $q_n=0$。振动壁面、阻抗边界和吸收边界则按第5.4节将 $q_n$ 代入右端：与时间导数成正比的部分移到左端进入边界阻尼矩阵 $\mathsf C^b$，含切向梯度的部分进入切向刚度矩阵 $\mathsf K^b$，其余进入载荷向量 $\mathbf F$。指定声压边界通过自由度消去施加。以静止介质为例：

- 振动壁面：$q_n=-a_n$（$a_n$ 沿外法向为正），载荷 $F_a$ 增加 $-\sum_f\frac{A_f}{2}a_{n,f}$；
- 阻抗边界：$q_n=-\dot p'/Z$，对角阻尼 $C_{aa}$ 增加 $\sum_f\frac{A_f}{2Z}$。

#### (3) 整体装配

把所有节点的声压未知量排列成向量 $\mathbf p$，最终得到半离散二阶常微分方程组：

$$
\boxed{
\mathsf M\ddot{\mathbf p}
+\mathsf C\dot{\mathbf p}
+\mathsf K\mathbf p
=\mathbf F(t)
}.
\tag{5.238}
$$

其中 $\mathsf M=\mathrm{diag}(g_a)$ 为对角集中质量矩阵，$\mathsf C$ 包含对流混合项式（5.236）与吸收/阻抗边界阻尼，$\mathsf K$ 包含内部对偶面刚度式（5.235）及必要的含流边界切向项，$\mathbf F$ 包含对偶控制体体积声源 $\int_{\Omega_a}\mathcal S\,\mathrm d\Omega$ 与振动壁面等自然边界输入。静止均匀介质且无耗散边界时 $\mathsf C=\mathbf 0$。

虽然方程按节点控制体建立，装配时按单元循环更方便，因为一个单元内的全部子控制体可以一次处理完：

```text
M = 0;  C = 0;  K = 0
对每个原始单元 e：
    计算形心 x_c
    对 e 的每个局部节点 a：
        取子多边形 (x_a, m_a+, x_c, m_a-)，按式(5.233a)求面积 |Ω_ae|
        M[a] += |Ω_ae| / (ρ0 c0²)
        在子多边形质心求 ∇N_b
        C[a,b] += 2 |Ω_ae| / (ρ0 c0) · (M_e·∇N_b)        （对所有 b）
        对两段对偶面 s = (m_a+ → x_c)、(x_c → m_a-)：
            A_s = (Δy_s, -Δx_s)
            在线段中点 x_s 求 ∇N_b
            K[a,b] -= (A_e ∇N_b)·A_s / ρ0                  （对所有 b）
对每条物理边界边 f：
    两个端点各按长度 A_f/2 累加边界项（见第5.4节）
施加指定声压
```

装配完成后应检查三项几何恒等式：$\sum_a|\Omega_{a,e}|=|\Omega_e|$、每个节点控制体的闭合面积矢量和 $\sum_s\mathbf A_s=\mathbf 0$（边界节点计入半边），以及积分点处 $\sum_b\nabla N_b=\mathbf 0$。

### 5.2.5 节点中心对偶有限体积法与原单元有限元法的辨析

若放弃对偶控制体 $\Omega_a$，改为以共享节点形函数 $N_a$ 作为权函数直接在原始单元 $\Omega_e$ 上作加权余量积分并分部积分，则得到：

$$
g_a^{e,\mathrm{FEM}}=\int_{\Omega_e}\frac{N_a}{\rho_{0e}c_{0e}^2}\,\mathrm d\Omega,
\qquad
C_{ab}^{e,\mathrm{FEM}}=\int_{\Omega_e}\frac{2N_a}{\rho_{0e}c_{0e}}\mathbf M_e\cdot\nabla N_b\,\mathrm d\Omega,
\qquad
K_{ab}^{e,\mathrm{FEM}}=\int_{\Omega_e}\frac{\nabla N_a\cdot(\mathsf A_e\nabla N_b)}{\rho_{0e}}\,\mathrm d\Omega.
$$

必须明确指出：**这种“原单元求积+共享节点形函数加权”的离散格式在数学上是行和集中质量的 $P_1/Q_1$ Galerkin 有限元法（FEM），并不是有限体积法**。两类方法的联系与区别总结如下：

| 比较项目 | 节点中心中位对偶有限体积法（本章核心算法） | 原单元积分+共享节点形函数加权（$P_1/Q_1$ 有限元法） |
|---|---|---|
| 积分区域与权函数 | 节点对偶控制体 $\Omega_a$，权函数为 $1$ | 原始网格单元 $\Omega_e$，权函数为形函数 $N_a$ |
| 空间算子离散方式 | 高斯散度定理转化为对偶面通量 $-\int_{\Gamma_{a,e}}\rho_0^{-1}(\mathsf A\nabla p')\cdot\mathbf n\,\mathrm d\Gamma$ | 弱形式分部积分转化为单元域积分 $\int_{\Omega_e}\rho_0^{-1}\nabla N_a\cdot(\mathsf A\nabla p')\,\mathrm d\Omega$ |
| 局部通量守恒 | 每条内部对偶面上相邻控制体通量严格大小相等、方向相反 | 仅满足全局 Galerkin 弱形式，无逐对偶面通量守恒 |
| 刚度矩阵对称性 | CST 网格与矩形网格对称；一般畸变 Q4 网格可能非对称 | 亚声速下所有三角形、四边形网格均严格对称 |
| 线性求解器选择 | 含对流或畸变 Q4 时采用非对称求解器（如 BiCGStab/GMRES 或直接法） | 静止介质无对流时对称正定（可用 CG/ICC）；含对流时仍非对称 |

对于常梯度三节点三角形（CST），中位对偶几何满足精确恒等式（注意右端为**整单元面积 $A_e$**，而非子控制体面积 $A_e/3$）：

$$
\int_{\Gamma_{a,e}}\mathbf n\,\mathrm d\Gamma=-A_e\nabla N_a,
\qquad
|\Omega_{a,e}|=\frac{A_e}{3}=\int_{\Omega_e}N_a\,\mathrm d\Omega,
$$

**恒等式的证明。** 常矢量场沿折线的通量只取决于两个端点。由式（5.235a），两段面积矢量之和等于从 $\mathbf m_{a+}$ 直接连到 $\mathbf m_{a-}$ 的线段的面积矢量，与中间点 $\mathbf x_c$ 无关。又因为

$$
\mathbf m_{a-}-\mathbf m_{a+}=\tfrac12(\mathbf x_{a+2}-\mathbf x_{a+1}),
$$

这里 $\mathbf x_{a+2}=\mathbf x_{a-1}$，所以

$$
\int_{\Gamma_{a,e}}\mathbf n\,\mathrm d\Gamma
=\frac12
\begin{bmatrix}
y_{a+2}-y_{a+1}\\
x_{a+1}-x_{a+2}
\end{bmatrix}
=-A_e\nabla N_a .
$$

以直角边长为 $h$ 的直角三角形（直角顶点为节点 $1$，$\rho_0=1$，$\mathbf M=0$）为例，$\int_{\Gamma_{1,e}}\mathbf n\,\mathrm d\Gamma=(h/2,h/2)$，得 $K_{11}^e=1$、$K_{12}^e=K_{13}^e=-1/2$，与 $P_1$ 有限元一致。

将其代入式（5.235）可得

$$
K_{ab}^{e,\mathrm{FVM}}
=-\frac1{\rho_{0e}}(\mathsf A_e\nabla N_b)\cdot(-A_e\nabla N_a)
=\frac{A_e}{\rho_{0e}}\nabla N_a\cdot(\mathsf A_e\nabla N_b)
=K_{ab}^{e,\mathrm{FEM}},
$$

且集中质量与对流混合矩阵同样逐系数相等。因此，CST 网格上的等价性只是线性三角形几何与中位对偶剖分的巧合，而非两种数值方法在概念上的等同。对于双线性四边形（包括规则矩形在内），中位对偶有限体积法与 $Q_1$ 有限元的单元刚度系数即已不同（例如单位正方形单元上对偶 FVM 虽仍对称但刚度权为 $(3/4,-1/4,-1/4,-1/4)$，而 $Q_1$ 有限元为 $(2/3,-1/6,-1/3,-1/6)$；一般畸变四边形下对偶 FVM 刚度还可能非对称），但两者在网格加密时均以二阶精度收敛于同一连续解。

把正方形单元的结果装配到均匀网格的内部节点上，可以直观看到两种格式的差别（图5.2-6）：二者都是九点模板，且都逼近 $-h^2\nabla^2p'$，但中位对偶 FVM 给边邻点更大的权重。

![均匀正方形网格上中位对偶 FVM 与 Q1 有限元的刚度模板](figures/chap5/fvm-06-stencil.svg)

**图5.2-6** 均匀正方形网格内部节点的刚度模板对比。

**同网格验证对照：中位对偶 FVM 与 $P_1/Q_1$ Galerkin FEM（7 组中网格算例）**

在相同网格、相同时间步与相同边界条件下，通过 `elastic_discretization` / `acoustic_discretization` 切换 `median_dual`（FVM）与 `finite_element`（FEM）对 7 组中网格声学算例进行直接对照（数据归档于 `validation/acoustic_fvm_fem_comparison_metrics.csv`，见图5.38）：

| 中网格对比算例 | 中位对偶 FVM $L_2$ | Galerkin FEM $L_2$ | 最大节点差 $|p_{\mathrm{FVM}}-p_{\mathrm{FEM}}|$ | FVM 矩阵非对称度 |
|---|---:|---:|---:|---:|
| 混合网格刚壁腔（中心差分） | $0.2965\%$ | $0.3522\%$ | $1.014\times10^{-3}$ | $2.092\times10^{-3}$ |
| 纯三角形 CST 刚壁腔 | $0.3251\%$ | $0.3251\%$ | **$1.000\times10^{-13}$** | $3.214\times10^{-15}$ |
| 纯四边形 Q4 刚壁腔 | $0.1055\%$ | $0.1190\%$ | $1.989\times10^{-4}$ | $2.787\times10^{-3}$ |
| 混合网格刚壁腔（Newmark） | $0.2809\%$ | $0.3390\%$ | $1.001\times10^{-3}$ | $2.092\times10^{-3}$ |
| 静止平面波 / 轴向对流波 | $0.4212\%$ / $0.9772\%$ | $0.4213\%$ / $0.9773\%$ | $1.28\times10^{-4}$ / $4.26\times10^{-4}$ | $2.30\times10^{-3}$ |
| 斜向对流平面波 | $2.1922\%$ | $2.4669\%$ | $7.766\times10^{-3}$ | $2.079\times10^{-3}$ |

结果显示：在纯 CST 三角形网格上，两种格式吻合至 **$1.00\times10^{-13}$** 机器舍入精度，严密印证了上述解析等价恒等式；而在所有畸变混合与 Q4 网格算例中，节点中心中位对偶 FVM 在保持逐条对偶面局部通量守恒的同时，其相对 $L_2$ 误差均略优于原单元 $Q_1$ Galerkin FEM。

![中网格上中位对偶声学 FVM 与 Galerkin FEM 误差对比](../validation/figures/acoustic_fvm_fem_comparison.svg)

**图5.38** 中位对偶有限体积法与 $P_1/Q_1$ Galerkin 有限元法在 7 组中网格声学基准上的相对 $L_2$ 误差对比（纯 CST 网格误差完全一致至 $10^{-13}$，畸变混合/Q4 网格上中位对偶 FVM 误差略低）。

### 5.2.6 双介质声学界面连续性

当计算域包含两种声阻抗不同的介质（如水与空气、冷热介质层）时，物理界面 $\Gamma_{12}$ 上满足声压连续与法向质点加速度（速度）连续：

$$
p'_1=p'_2,
\qquad
\frac{1}{\rho_{0,1}}\frac{\partial p'_1}{\partial n}
=\frac{1}{\rho_{0,2}}\frac{\partial p'_2}{\partial n}
\qquad \text{在 }\Gamma_{12}\text{ 上}.
$$

在节点中心中位对偶有限体积法中，由于共享界面节点天然满足 $p'_1=p'_2$，而两侧原始单元内的对偶控制面通量均以守恒形式 $-\rho_{0e}^{-1}(\mathsf A_e\nabla p')\cdot\mathbf n$ 分别按各自单元密度 $\rho_{0e}$ 组装并叠加到界面节点的控制体平衡中，因此界面两侧的法向加权梯度通量自动满足弱守恒平衡，无需在材料界面上额外设置内部边界条件。当平面波垂直入射至两种静止介质的界面时，理论反射与透射系数由声阻抗 $Z_i=\rho_{0,i}c_{0,i}$ 精确决定：

$$
R=\frac{Z_2-Z_1}{Z_2+Z_1},
\qquad
T=\frac{2Z_2}{Z_1+Z_2}.
$$

**验证算例：双介质声阻抗跃变界面 Fresnel 透反射（`two_medium_reflection` / `transmission`）**

- **算例描述**：一维声导管 $[0,4]\times[0,0.5]\ \mathrm{m}^2$ 在 $x=2.0\ \mathrm{m}$ 处分隔为两种均匀介质：左侧介质 1 取 $\rho_1=1.0, c_1=1.0$（声阻抗 $Z_1=1.0$），右侧介质 2 取 $\rho_2=2.0, c_2=1.5$（声阻抗 $Z_2=3.0$），上下硬壁、两端吸收。入射高斯脉冲由介质 1 正入射界面，在 $x=1.2\ \mathrm{m}$ 与 $x=3.0\ \mathrm{m}$ 处布置测点记录入射、反射与透射脉冲，对照 Fresnel 理论值 $R=(3-1)/(3+1)=0.5000$、$T=6/4=1.5000$ 以及介质 2 内按 $c_2=1.5$ 传播的理论到达时刻 $1.6667\ \mathrm{s}$。
- **结果与分析**：如图5.39所示，未在 $x=2.0\ \mathrm{m}$ 处人为施加任何内部界面条件，仅凭节点共享声压与对偶面通量 $-\rho_{0e}^{-1}\nabla p'\cdot\mathbf n$ 守恒组装，实测反射系数 $R=\mathbf{0.4978}$（相对误差 **$0.446\%$**）、透射系数 $T=\mathbf{1.4971}$（误差 **$0.195\%$**），透射脉冲在 $x=3.0\ \mathrm{m}$ 的到达时刻为 $1.6750\ \mathrm{s}$（误差 $0.50\%$），严格证实了声压与 $\rho_0^{-1}\partial_n p'$ 自然界面连续性。

![双介质声阻抗跃变界面透射与反射波形检验](../validation/figures/acoustic_two_medium_history.svg)

**图5.39** 双介质（$Z_1=1,Z_2=3$）声波垂直入射的反射与透射时间历程：节点对偶面守恒通量自动满足声压与 $\rho_0^{-1}\partial_n p'$ 连续性（$R,T$ 误差均低于 $0.45\%$）。

## 5.3 时间积分与频域形式

式（5.238）给出了半离散系统的一般形式。时间推进只依赖 $\mathsf M$、$\mathsf C$、$\mathsf K$ 和 $\mathbf F(t)$，与边界条件和声源的具体形式无关；它们对这些矩阵和向量的贡献分别在第5.4节和第5.5节给出。

### 5.3.1 显式中心差分

二阶时间导数采用中心差分：

$$
\ddot{\mathbf p}^{\,n}
\approx\frac{\mathbf p^{n+1}-2\mathbf p^n+\mathbf p^{n-1}}{\Delta t^2}.
\tag{5.239}
$$

一阶时间导数可使用二阶中心差分

$$
\dot{\mathbf p}^{\,n}
\approx\frac{\mathbf p^{n+1}-\mathbf p^{n-1}}{2\Delta t},
\tag{5.240}
$$

也可对混合项采用向后差分近似

$$
\left.\frac{\partial(\mathbf M\cdot\nabla p')}{\partial t}\right|^n
\approx\frac{(\mathbf M\cdot\nabla p')^n-(\mathbf M\cdot\nabla p')^{n-1}}{\Delta t}.
\tag{5.241}
$$

后差只有一阶时间精度，与二阶空间项和二阶时间导数组合后可能降低整体精度；若目标是二阶声学推进，宜优先采用相容的中心形式或经过验证的其他二阶格式。

将式（5.239）和式（5.240）代入式（5.238），得到

$$
\left(\frac{\mathsf M}{\Delta t^2}+\frac{\mathsf C}{2\Delta t}\right)\mathbf p^{n+1}
=\mathbf F^n-\mathsf K\mathbf p^n
+\frac{2\mathsf M}{\Delta t^2}\mathbf p^n
+\left(\frac{\mathsf C}{2\Delta t}-\frac{\mathsf M}{\Delta t^2}\right)\mathbf p^{n-1}.
\tag{5.242}
$$

当 $\mathsf C=0$ 且 $\mathsf M$ 为对角矩阵时，可直接逐节点更新，形成完全显式格式。若存在对流混合项、吸收边界或一致阻尼矩阵，即使时间导数采用中心差分，也可能需要求解一个线性系统。

初始步还需 $\mathbf p^{-1}$。可根据初始 $\dot{\mathbf p}^0$ 和初始加速度构造相容起步值，或用一阶起步后尽快切换到二阶格式；不应不加说明地令 $\mathbf p^{-1}=\mathbf p^0$，因为这相当于额外假设初始速度为零。

### 5.3.2 Newmark 方法

令 $\mathbf v_p=\dot{\mathbf p}$、$\mathbf a_p=\ddot{\mathbf p}$。Newmark 假设为

$$
\mathbf p_{n+1}=\mathbf p_n+\Delta t\mathbf v_{p,n}
+\Delta t^2\left[\left(\frac12-\beta\right)\mathbf a_{p,n}
+\beta\mathbf a_{p,n+1}\right],
\tag{5.243}
$$

$$
\mathbf v_{p,n+1}=\mathbf v_{p,n}
+\Delta t[(1-\gamma)\mathbf a_{p,n}+\gamma\mathbf a_{p,n+1}].
\tag{5.244}
$$

定义系数

$$
\begin{aligned}
&a_0=\frac1{\beta\Delta t^2},&&a_1=\frac\gamma{\beta\Delta t},\\
&a_2=\frac1{\beta\Delta t},&&a_3=\frac1{2\beta}-1,\\
&a_4=\frac\gamma\beta-1,&&a_5=\frac{\Delta t}{2}\left(\frac\gamma\beta-2\right).
\end{aligned}
\tag{5.245}
$$

则新时间层的二阶和一阶导数为

$$
\mathbf a_{p,n+1}
=a_0(\mathbf p_{n+1}-\mathbf p_n)-a_2\mathbf v_{p,n}-a_3\mathbf a_{p,n},
\tag{5.246}
$$

$$
\mathbf v_{p,n+1}
=a_1(\mathbf p_{n+1}-\mathbf p_n)-a_4\mathbf v_{p,n}-a_5\mathbf a_{p,n}.
\tag{5.247}
$$

代入 $\mathsf M\mathbf a_{p,n+1}+\mathsf C\mathbf v_{p,n+1}+\mathsf K\mathbf p_{n+1}=\mathbf F_{n+1}$，得到以 $\mathbf p_{n+1}$ 为未知量的系统

$$
\widehat{\mathsf K}\mathbf p_{n+1}=\widehat{\mathbf F}_{n+1},
\tag{5.248}
$$

其中

$$
\widehat{\mathsf K}=\mathsf K+a_0\mathsf M+a_1\mathsf C,
\tag{5.249}
$$

$$
\begin{aligned}
\widehat{\mathbf F}_{n+1}={}&\mathbf F_{n+1}
+\mathsf M(a_0\mathbf p_n+a_2\mathbf v_{p,n}+a_3\mathbf a_{p,n})\\
&+\mathsf C(a_1\mathbf p_n+a_4\mathbf v_{p,n}+a_5\mathbf a_{p,n}).
\end{aligned}
\tag{5.250}
$$

求解后，再用式（5.246）和式（5.247）更新两个时间导数。初始二阶导数应由初始平衡计算：

$$
\mathsf M\mathbf a_{p,0}
=\mathbf F_0-\mathsf C\mathbf v_{p,0}-\mathsf K\mathbf p_0.
\tag{5.251}
$$

$\gamma=1/2$、$\beta=1/4$ 为平均加速度法。对于对称正定的 $\mathsf M$、$\mathsf K$ 和非负阻尼矩阵的标准线性系统，它无条件稳定且二阶精度；含非对称对流矩阵时仍应检查完整离散算子的谱性质。$\gamma=1/2$、$\beta=0$ 时 Newmark 关系退化为显式中心差分形式，时间步受到条件稳定限制。

无条件稳定不代表时间步可以任意大。声周期内仍需足够采样点，平均流、边界阻抗和最高关注频率都应纳入时间精度评估。

### 5.3.3 频域 Helmholtz 形式

若所有系数不随时间变化，且声源和响应均为稳态简谐量，采用 $e^{\mathrm i\omega t}$ 约定可得

$$
(-\omega^2\mathsf M+\mathrm i\omega\mathsf C+\mathsf K)
\widehat{\mathbf p}=\widehat{\mathbf F}.
\tag{5.252}
$$

频域法不需要逐步推进，适合扫频、阻抗边界和模态分析，但每个频率都要求解复数稀疏系统。平均流和阻抗可能使矩阵非对称、非 Hermitian，不能直接套用仅适用于实对称正定矩阵的求解器。

## 5.4 边界条件处理

边界条件通过节点控制体的边界通量进入离散方程：内部对偶面通量已装配进 $\mathsf K$，剩下的是式（5.237）中真实边界半边上的 $q_n$。不同边界条件的区别只在于 $q_n$ 如何给定，以及它最终进入哪个矩阵或向量：

| 边界类型 | 给定关系 | 离散处理 | 所在小节 |
|---|---|---|---|
| 绝对硬壁 | $q_n=0$ | 不需任何操作 | 5.4.1 |
| 振动壁面 | $q_n$ 由法向加速度给定 | 进入载荷向量 $\mathbf F$ | 5.4.1 |
| 阻抗与静止介质吸收 | $q_n$ 与 $\dot p'$ 成正比 | 进入阻尼矩阵 $\mathsf C$ | 5.4.2 |
| 平均流出流 | $q_n$ 含 $p'_t$ 与切向梯度 | 进入 $\mathsf C$ 和 $\mathsf K$ | 5.4.3 |
| 指定声压 | $p'=\overline p'_b$ | 消去自由度 | 5.4.3 |

### 5.4.1 绝对硬边界与振动壁面

静止绝对硬边界的法向质点速度为零，因此

$$
\nabla p'\cdot\mathbf n=\frac{\partial p'}{\partial n}=0.
\tag{5.253}
$$

在静止各向同性介质中，这对应齐次 Neumann 条件，边界声学通量为零。若壁面以法向加速度 $a_n$ 振动，则由线性 Euler 方程有

$$
\frac{\partial p'}{\partial n}=-\rho_0a_n.
\tag{5.254}
$$

该条件把结构振动输入声场，是结构声耦合的基础。对于含平均流的完整算子，法向通量还包含 $\mathbf M\otimes\mathbf M$ 和切向导数，不能在所有情况下都把两个边界积分同时简单置零。

**验证算例：刚性矩形声学腔模态与简谐振动活塞行波辐射（`cavity_*` 与 `piston_*`）**

1. **刚性矩形声学腔 $(2,1)$ 驻波模态（`cavity_coarse/medium/fine`）**
   - **算例描述**：四壁全硬壁（式 5.253）矩形腔，静止均匀介质 $\rho_0=1, c_0=1$，以解析 $(2,1)$ 驻波本征模态初始化并自由振荡多个周期，分别检验粗/中/细三级混合网格、纯 CST 网格、纯 Q4 网格以及显式中心差分与隐式 Newmark 时间推进。
   - **结果与分析**：如图5.40所示，三级混合网格相对 $L_2$ 误差依次为 $1.149\%\to 0.2965\%$（阶 $1.954$）$\to \mathbf{0.0628\%}$（阶 **$2.239$**），数值频率误差仅 $-0.0604\%$，无耗散能量漂移低至 $2.37\times10^{-6}$，验证了刚壁零通量条件与二阶时空离散精度。
2. **简谐振动活塞行波辐射（`piston_coarse/medium/fine`）**
   - **算例描述**：在 $[0,4]\times[0,0.5]\ \mathrm{m}^2$ 三级畸变混合网格导管（`40×8` / `80×16` / `160×32`）左端施加法向振动加速度边界条件（式 5.254）$a_n(t)=2\pi\cos(2\pi t)$（附单周期零直流偏置余弦启振包络），右端设吸收出口，在导管内激发向右传播的解析行波 $p'(x,t)=\sin[2\pi(t-x)]$。
   - **结果与分析**：如图5.41所示，随着网格加密，全波段行波相对 $L_2$ 误差从 $26.88\%\to 6.445\%$（阶 $2.061$）$\to \mathbf{1.594\%}$（实测阶 **$2.016$**），严格验证了半边长边界加速度通量 $F_a^{b,f}=+\frac{A_f}{2}a_{n,\mathrm{in}}$ 的幅值与相位正确性。

![刚性矩形声学腔 (2,1) 模态网格收敛曲线](../validation/figures/acoustic_cavity_convergence.svg)

**图5.40** 刚性矩形声学腔 $(2,1)$ 模态的节点中心中位对偶有限体积网格收敛曲线（细网格相对 $L_2=0.0628\%$，二阶收敛）。

![简谐振动活塞边界激发的一维行波声压剖面与解析解对比](../validation/figures/acoustic_piston_line.svg)

**图5.41** 简谐振动活塞（法向加速度 Neumann 边界式 5.254）辐射的行波声压剖面与解析解对比（三级畸变混合网格实测收敛阶 $2.016$）。

### 5.4.2 阻抗边界与静止介质吸收边界

局部反应阻抗边界以 $p'=Z\mathbf u'\cdot\mathbf n$ 联系声压和法向质点速度。若 $Z$ 为与时间无关的常数，则

$$
\frac{\partial p'}{\partial n}
=-\frac{\rho_0}{Z}\frac{\partial p'}{\partial t}.
\tag{5.255}
$$

当 $Z=\rho_0c_0$ 时得到平面波吸收边界：

$$
\boxed{
\frac1{c_0}\frac{\partial p'}{\partial t}
+\frac{\partial p'}{\partial n}=0
}.
\tag{5.256}
$$

它只精确吸收垂直入射的平面波，对斜入射、近场和非平面波仍有反射。频变阻抗应在频域使用，或通过合适的时域卷积、辅助变量模型实现。

将式（5.256）代入静止介质边界扩散通量，得到

$$
\int_{\Gamma_{a,b}}\frac1{\rho_0}
\frac{\partial p'}{\partial n}\,\mathrm d\Gamma
=-\int_{\Gamma_{a,b}}\frac1{\rho_0c_0}
\frac{\partial p'}{\partial t}\,\mathrm d\Gamma.
\tag{5.257}
$$

因此吸收边界在 $\mathsf C$ 中增加真正具有耗散作用的正贡献。在节点中心有限体积法中，边界通量直接在节点 $a$ 的真实边界控制面 $\Gamma_{a,b}$ 上积分（对二维边界边 $f$，两端点各自承担半边长 $A_f/2$）。

对于一般局部反应阻抗 $Z$（静止介质下 $M_n=0$），只需将式（5.257）中的 $\rho_0c_0$ 替换为 $Z$，得到边界边 $f$ 对端点 $a$ 的对角阻尼贡献 $C_{aa}^{b,f}=\frac{A_f}{2Z}$；当 $Z=\rho_0c_0$ 时恢复完全匹配平面波吸收边界，当 $Z\to\infty$ 时退化为绝对硬壁。对于以法向加速度 $a_n$ 振动的壁面（静止介质下 $\partial p'/\partial n=-\rho_0 a_n$），自然通量 $q_n=-a_n$，在节点控制体右端载荷向量中贡献 $F_a^{b,f}=-\frac{A_f}{2}a_n$（注意符号取决于法向指向：当 $\mathbf n_f$ 为声学域外法向、结构外法向 $\mathbf n_s=-\mathbf n_f$ 且 $a_{n,s}=\ddot{\mathbf u}_s\cdot\mathbf n_s$ 时，$\partial p'/\partial n_f=+\rho_0 a_{n,s}$，对声学控制体右端贡献 $+\frac{A_f}{2}a_{n,s}$）。

**验证算例：一维声导管局部阻抗与吸收边界反射检验（`impedance_high_z` / `low_z` 与 `absorbing` / `rigid`）**

- **算例描述**：在 $[0,4]\times[0,0.5]\ \mathrm{m}^2$ 混合网格声导管（3,381 节点，$\rho_0=1, c_0=1$）内激发向右传播的定向高斯脉冲，右端分别设置四种阻抗边界：高阻抗 $Z=3.0\rho_0c_0$、低阻抗 $Z=0.5\rho_0c_0$、匹配吸收边界 $Z=1.0\rho_0c_0$ 以及绝对硬壁 $Z\to\infty$，比较测点记录的入射脉冲与反射脉冲峰值比 $R=(Z-\rho_0c_0)/(Z+\rho_0c_0)$。
- **结果与分析**：如图5.42—5.43所示：
  - **高阻抗（$Z=3.0\rho_0c_0$）**：实测带符号反射系数 $R=\mathbf{+0.4947}$（解析值 $+0.5000$，相对误差 $1.06\%$），准确呈现同相部分反射；
  - **低阻抗（$Z=0.5\rho_0c_0$）**：实测 $R=\mathbf{-0.3330}$（解析值 $-1/3$，相对误差 **$0.086\%$**），精确捕捉声压越过软阻抗界面的相位反转（负反射脉冲）；
  - **匹配吸收（$Z=\rho_0c_0$）与刚壁对照**：吸收出口的残余反射比仅 **$0.235\%$**（超过 $99.99\%$ 入射声能被边界阻尼项耗散），而硬壁对照反射比为 **$99.56\%$**，彻底验证了边界阻尼项 $C_{aa}^{b,f}=A_f/(2Z)$ 的耗散符号与幅值精度。

![高/低声阻抗边界脉冲反射波形与解析反射系数对比](../validation/figures/acoustic_impedance_history.svg)

**图5.42** 有限局部反应声阻抗边界（$Z=3\rho_0c_0$ 同相反射与 $Z=0.5\rho_0c_0$ 反相反射）时间历程与解析反射系数 $R=(Z-\rho_0c_0)/(Z+\rho_0c_0)$ 对比。

![匹配吸收边界与刚性硬壁高斯脉冲反射对比](../validation/figures/acoustic_absorption_history.svg)

**图5.43** 一维声导管匹配吸收出口（反射比 $0.235\%$）与刚性硬壁（反射比 $99.56\%$）脉冲反射历程对比。

### 5.4.3 平均流出流与指定声压边界

平均流存在时，一维出射特征可近似写为

$$
\frac1{U_n+c_0}\frac{\partial p'}{\partial t}
+\frac{\partial p'}{\partial n}=0,
\tag{5.258}
$$

其中 $U_n=\mathbf u_0\cdot\mathbf n$ 为沿外法向的平均流速度（要求 $U_n+c_0>0$，即法向出射声速为正）。将声压梯度分解为法向与切向两部分 $\nabla p'=\mathbf n p'_n+\nabla_t p'$，并代入式（5.258）的出射特征，可得含平均流的自然边界通量：

$$
q_n=\frac1{\rho_0}(\mathsf A\nabla p')\cdot\mathbf n
=-\frac{1-M_n^2}{\rho_0c_0(1+M_n)}p'_t
-\frac{M_n}{\rho_0}\mathbf M\cdot\nabla_t p'.
$$

将其代入 $-\int_{\Gamma_{a,b}} q_n\,\mathrm d\Gamma$，并把节点 $a$ 处的声压变化率近似为 $\dot p'_a$，即得对偶控制体在边界边 $f$ 上对端点 $a$ 的对角阻尼与切向刚度贡献：

$$
C_{aa}^{b,f}=\frac{A_f}{2}\frac{1-M_n^2}{\rho_0c_0(1+M_n)},
\qquad
K_{ab}^{b,f}=-\frac{A_f}{2}\frac{(\mathsf A^{\mathrm T}\mathbf n_f)\cdot\nabla_t N_b(\mathbf x_f)}{\rho_0}
=+\frac{A_f}{2}\frac{M_n}{\rho_0}\mathbf M\cdot\nabla_t N_b(\mathbf x_f).
$$

静止介质中（$M_n=0$）切向项自动消失并退化回式（5.257）；若存在斜向或切向平均流与非零切向声压梯度，则必须保留上述完整张量分解。多维出流还涉及涡波、熵波和不同入射角，必要时可采用第8章讨论的特征边界、Tam 条件或 PML。

指定声压 $p'=\overline p'_b$ 属于 Dirichlet 条件，通过自由度消去施加。把节点分为自由节点集 $F$ 和指定节点集 $D$，由于 $\mathsf M$ 为对角阵，自由节点满足

$$
\mathsf M_{FF}\ddot{\mathbf p}_F+\mathsf C_{FF}\dot{\mathbf p}_F+\mathsf K_{FF}\mathbf p_F
=\mathbf F_F-\mathsf C_{FD}\dot{\overline{\mathbf p}}_D-\mathsf K_{FD}\overline{\mathbf p}_D .
$$

边界条件必须进入与其物理含义相同的通量项。仅在求解完成后覆盖边界节点声压，不能等价实现吸收边界或振动壁面。

**验证算例：斜向平均流吸收边界（`complex_acoustic_oblique_absorbing`）**

- **算例描述**：在 $[0,4]^2$（$60\times60$ 网格）内施加非轴向平均流 $\mathbf M=(0.2,0.15)$（$|\mathbf M|=0.25$），中心布置 $f=1\ \mathrm{Hz}$ 高斯单极子声源（见第5.5.3节），四周均施加含切向修正的斜向对流吸收边界，独立检验式（5.258）的边界切向刚度项 $K_{ab}^{b,f}$。
- **结果与分析**：波阵面无角点伪反射，沿来流轴实测上游波长 $0.736$（理论 $0.75$）、下游波长 $1.239$（理论 $1.25$），多普勒波长比 $1.685$ vs. 精确 $1.667$（误差 **$1.10\%$**）。

## 5.5 声源项处理

边界条件通过控制体边界通量进入离散方程，声源则是控制体内部的体积项。本节先给出声源项的物理来源，再说明它在对偶控制体上的离散与归一化。

### 5.5.1 含声源的控制方程

在第5.1节的线性化方程中保留质量源和体积力。设 $q$ 为单位体积流体的体积注入率（量纲 $\mathrm{s^{-1}}$），$\mathbf f$ 为作用在**流体**上的单位体积力（量纲 $\mathrm{N/m^3}$），则

$$
\frac1{\rho_0c_0^2}\mathcal D_0p'+\nabla\cdot\mathbf u'=q,
\tag{5.258a}
$$

$$
\rho_0\mathcal D_0\mathbf u'=-\nabla p'+\mathbf f.
\tag{5.258b}
$$

对式（5.258a）作用 $\mathcal D_0$，再减去式（5.258b）除以 $\rho_0$ 后的散度，在 $\rho_0$、$c_0$、$\mathbf u_0$ 局部为常数时消去 $\mathbf u'$，得

$$
\frac1{\rho_0c_0^2}\mathcal D_0^2p'
-\nabla\cdot\left(\frac1{\rho_0}\nabla p'\right)
=\underbrace{\mathcal D_0q}_{\text{单极子}}
\;\underbrace{-\,\nabla\cdot\left(\frac{\mathbf f}{\rho_0}\right)}_{\text{偶极子}}
\equiv\mathcal S.
\tag{5.258c}
$$

这就是第5.2节中加在式（5.230）右端的体积声源 $\mathcal S$（量纲 $\mathrm{s^{-2}}$）。两类源的物理意义不同：

- **单极子**：来自非定常的质量（体积）注入，如脉动气泡、扬声器活塞的低频等效源；有平均流时 $\mathcal D_0q=\partial q/\partial t+\mathbf u_0\cdot\nabla q$。
- **偶极子**：来自非定常的外力，如绕流物体对流体的脉动反作用力（Curle 声类比中的载荷噪声）。它是一个散度形式的源，全域积分为零。
- **四极子**：来自湍流应力（Lighthill 声类比），本项目未实现。

### 5.5.2 控制体离散与空间归一化

声源在控制体上积分得到节点载荷：

$$
F_a^{S}=\int_{\Omega_a}\mathcal S\,\mathrm d\Omega .
\tag{5.258d}
$$

点源或紧致源不能简单地把数值放到单个节点上，否则空间支撑宽度随网格尺寸 $h$ 变化，结果无法做网格收敛。做法是用固定宽度 $\sigma$ 的归一化高斯核 $G_\sigma(\mathbf x-\mathbf x_0)$ 描述空间分布，满足 $\int_\Omega G_\sigma\,\mathrm d\Omega=1$。离散时记

$$
\gamma_a=\exp\left(-\frac{|\mathbf x_a-\mathbf x_0|^2}{2\sigma^2}\right),
\qquad
G_a=\frac{\gamma_a}{\sum_bV_b\gamma_b},
$$

其中 $V_a$ 为节点对偶控制体面积。于是 $\sum_aV_aG_a=1$ 在任意网格上精确成立。$\sigma$ 宜不小于网格尺寸，并远小于波长，使源既能被网格分辨又保持声学紧致。

### 5.5.3 单极子声源

取 $\mathcal S=s(t)\,G_\sigma(\mathbf x-\mathbf x_0)$，其中 $s(t)$ 为声源总强度。对简谐点源，

$$
s(t)=A\,r(t)\sin(2\pi ft+\varphi),
\qquad
r(t)=
\begin{cases}
\tfrac12\left[1-\cos(\pi t/T_r)\right],&t<T_r,\\
1,&t\ge T_r,
\end{cases}
$$

$r(t)$ 是启动斜坡，用于避免突然加载产生的宽频瞬态（$T_r=0$ 时取 $r=1$）。节点载荷为

$$
F_a(t)=s(t)\,V_aG_a,
\qquad
\sum_aF_a(t)=s(t).
\tag{5.258e}
$$

总源强与网格无关。需要注意，这里直接给定的是 $\mathcal S$ 的强度；若已知的物理量是体积注入率 $q$，应先按 $\mathcal D_0q$ 换算。

**验证算例：二维单极子柱面辐射与对流多普勒（`radiation_*`）**

- **算例描述**：在 $[-4,4]^2$ 混合网格区域（6,561 节点，四周全吸收边界）中心布置 $f=1\ \mathrm{Hz}$ 的归一化高斯单极子声源，分别计算静止介质（$M=0$）与水平对流介质（$M=0.3$）中的柱面波辐射。
- **结果与分析**：如图5.44—5.45所示，静止介质中测得半径比 $p_{\mathrm{rms}}(r=1)/p_{\mathrm{rms}}(r=2)=\mathbf{1.4172}$，与二维柱面几何扩散渐近比 $\sqrt{2}=1.4142$ 仅差 **$0.208\%$**（$x/y$ 各向同性误差 $1.12\%$）；水平对流 $M=0.3$ 时，上游波长压缩至 $0.70$、下游拉伸至 $1.30$，实测多普勒波长比 $\lambda_{\mathrm{down}}/\lambda_{\mathrm{up}}=\mathbf{1.8406}$（精确值 $(1+M)/(1-M)=1.8571$，误差 **$0.889\%$**）。

![二维点源静止与 M=0.3 平均流对流辐射声压云图](../validation/figures/acoustic_radiation_contour.svg)

**图5.44** 二维柱面点源在静止（$M=0$）与对流（$M=0.3$）介质中的辐射声压云图对比，清晰展示上游波长压缩与下游波长拉伸。

![二维点源对流多普勒波长比与 1/sqrt(r) 几何衰减检验](../validation/figures/acoustic_radiation_doppler.svg)

**图5.45** 二维点源辐射 $1/\sqrt{r}$ 几何扩散（误差 $0.208\%$）与 $M=0.3$ 多普勒波长比（误差 $0.889\%$）定量检验。

### 5.5.4 流致偶极子声源

低马赫数钝体绕流（如圆柱卡门涡街风鸣音）中，物体尺寸远小于波长，可把脉动气动力当作紧致偶极子。设流场求解器给出的是**物体所受的力** $\mathbf F_b(t)$（二维为单位展长的力），则流体受到的反作用力密度为 $\mathbf f=-\mathbf F_b(t)\,G_\sigma(\mathbf x-\mathbf x_0)$。代入式（5.258c），在声源区 $\rho_0$ 均匀时

$$
\mathcal S=\nabla\cdot\left(\frac{\mathbf F_bG_\sigma}{\rho_0}\right)
=\frac1{\rho_0}\mathbf F_b\cdot\nabla G_\sigma,
\qquad
\nabla G_\sigma=-\frac{\mathbf x-\mathbf x_0}{\sigma^2}G_\sigma .
$$

离散时在节点上取 $\nabla G_\sigma$ 的解析值，定义节点矢量权重

$$
\mathbf w_a=\frac{V_a}{\rho_{0a}}\nabla G_\sigma(\mathbf x_a),
\qquad
\nabla G_\sigma(\mathbf x_a)=-\frac{\mathbf x_a-\mathbf x_0}{\sigma^2}G_a,
$$

其中 $\rho_{0a}$ 为节点相邻单元密度的面积加权平均。

连续偶极子源的全域积分为零，但逐节点求和时，网格截断或非对称采样会留下残余 $\sum_a\mathbf w_a\ne\mathbf 0$，相当于混入虚假单极子，严重污染低频远场指向性。因此按高斯核分布扣除残余（**零单极子修正**）：

$$
\mathbf w_a\leftarrow\mathbf w_a-V_aG_a\sum_b\mathbf w_b,
\qquad
F_a(t)=r(t)\,\mathbf w_a\cdot\mathbf F_b(t).
\tag{5.258f}
$$

由 $\sum_aV_aG_a=1$ 可知修正后 $\sum_a\mathbf w_a=\mathbf 0$，从而在机器精度内保持纯偶极子特征与 $\cos\theta/\sin\theta$ 远场“8”字指向性。$\mathbf F_b(t)$ 由流场计算的时间历程线性插值得到；声学计算只关心脉动部分，应事先扣除时均力。

振动壁面同样向声场辐射能量，但它在离散上是边界通量而不是体积源，处理方法见第5.4.1节。

**验证算例：$Re=150,\ M=0.2$ 二维圆柱卡门涡街风鸣音（`cylinder_aeolian`）**

- **算例描述**：参照 Inoue & Hatakeyama（2002）经典圆柱气动发声基准，取 $D=U_0=\rho_0=1$、$\nu=1/150$（$Re_D=150$）、$c_0=5$（$M=0.2$）。采用单向混合气动声学流程：近场由不可压缩 `SimpleSolver`（2,304 单元贴体 O 型网格，BDF2，$\Delta t=0.02$）求解非定常卡门涡街脱落，提取末三个完整脱落周期（$t\in[81.58,100.0]$）去均值后的脉动升阻力时程；远场声学域取 $[-20,20]\times[-15,15]$（4,941 节点、7,200 混合三角形/四边形单元，四周对流吸收边界，中心差分 $\Delta t=0.02$，$Co_{\max}=0.24$），通过带**零单极子正则化**的紧致高斯 Curle 偶极子声源 $\nabla\cdot(\mathbf Fg/\rho_0)$ 在均匀平均流 $\mathbf u_0=(1,0)$ 中辐射声压。
- **结果与分析**：如图5.46—5.48所示，近场涡街脱落周期为 $6.1433$，测得 Strouhal 数 $St=\mathbf{0.1628}$（Inoue DNS 参考 $0.183$）、平均阻力系数 $\overline{C_d}=\mathbf{1.3742}$（参考 $1.32$，偏差 $+4.11\%$）、升力半幅 $C_l'=0.4149$（阻力二倍频脉动幅值 $0.0130$）。远场 $r=10D$ 处测得横向基频声压幅值 $4.619\times10^{-3}$、轴向基频幅值 $1.250\times10^{-4}$，**横/轴向声压幅值比高达 $36.94$**，极坐标指向性与理想横向升力偶极子 $|\sin\theta|$ “8”字形高度一致，同时清晰呈现 $M=0.2$ 平均流导致的上游波阵面压缩和略微向上游偏转的辐射瓣。需说明的是，该算例为单向混合气动声学验证（而非全可压缩 DNS），近场粗网格尺寸与有界计算域决定了脉动升力幅值的定量偏差，但准确验证了零单极子 Curle 偶极子离散与对流声辐射链路。

![Re=150 二维圆柱绕流卡门涡街近场涡量云图](../validation/figures/cylinder_aeolian_vorticity.svg)

**图5.46** $Re=150$ 二维圆柱绕流非定常卡门涡街近场瞬时涡量云图（Strouhal 数 $St=0.1628$，平均阻力系数 $\overline{C_d}=1.374$）。

![圆柱风鸣音零单极子 Curle 偶极子对流声压辐射云图](../validation/figures/cylinder_aeolian_pressure.svg)

**图5.47** 基于近场脉动升阻力与零单极子正则化 Curle 偶极子驱动的 $M=0.2$ 圆柱风鸣音远场声压云图（呈典型横向反对称辐射瓣及对流不对称性）。

![r=10D 远场声压指向性与理想横向升力偶极子 |sin(theta)| 曲线对比](../validation/figures/cylinder_aeolian_directivity.svg)

**图5.48** $r=10D$ 处基频声压指向性极坐标分布与理想横向升力偶极子 $|\sin\theta|$ 形状对比（横/轴向幅值比达 $36.94$）。

## 5.6 稳定性、数值色散与验证

### 5.6.1 正三角形网格上的色散分析

对静止均匀介质中的二维正三角形网格，中心差分离散可写为

$$
\frac{p_{i,j}^{n+1}-2p_{i,j}^n+p_{i,j}^{n-1}}{\Delta t^2}
=\frac{2c_0^2}{3\Delta x^2}
\left(\sum_{q=1}^{6}p_q^n-6p_{i,j}^n\right),
\tag{5.259}
$$

其中 $p_q$ 为六个相邻节点声压，$\Delta x$ 为正三角形边长。设复振幅为 $\hat p_a$（与背景静压 $p_0$ 区分）的平面波

$$
p_{i,j}^n=\hat p_a\exp[\mathrm i(\omega n\Delta t-k_xx_i-k_yy_j)],
\qquad
(\omega/c_0)^2=k_x^2+k_y^2.
\tag{5.260}
$$

代入后得到数值色散关系

$$
\sin^2\left(\frac{\omega\Delta t}{2}\right)
=\frac{c_0^2\Delta t^2}{6\Delta x^2}
\left[
8-\left(2\cos\frac{k_x\Delta x}{2}
+\cos\frac{\sqrt3k_y\Delta x}{2}\right)^2
+\cos^2\frac{\sqrt3k_y\Delta x}{2}
\right].
\tag{5.261}
$$

当 $\Delta x\to0$、$\Delta t\to0$ 时，它恢复连续色散关系 $\omega^2=c_0^2(k_x^2+k_y^2)$。稳定性要求右端对所有可解析波数都不超过1；由括号项的最大值可得到该特定格式的条件

$$
\frac{c_0\Delta t}{\Delta x}\leq\sqrt{\frac23}.
\tag{5.262}
$$

这一推导同时说明：稳定时间步来自**整个空间—时间离散算子的谱范围**，不能仅根据波速和单元类型凭经验确定。

### 5.6.2 CFL 参考值与平均流修正

对于静止介质中常见规则网格的显式中心差分格式，稳定性参考上限如下：

| 单元类型 | 稳定性参考条件 |
|---|---|
| 二维正三角形 | $c_0\Delta t/\Delta x\leq\sqrt{2/3}$ |
| 二维规则四边形 | $c_0\Delta t/\Delta x\leq1$ |
| 正四面体 | $c_0\Delta t/\Delta x\leq1/\sqrt2$ |
| 规则三棱柱 | $c_0\Delta t/\Delta x\leq1/\sqrt2$ |
| 规则六面体 | $c_0\Delta t/\Delta x\leq1$ |

一般可写成

$$
Co=\frac{c_{\mathrm{eff}}\Delta t}{h_{\mathrm{eff}}}
\leq\eta Co_{\max},
\tag{5.263}
$$

其中 $\eta<1$ 为安全裕量。含平均流时，最大特征传播速度至少应考虑 $|\mathbf u_0|+c_0$，而不能只使用 $c_0$。扭曲网格、非均匀介质、混合单元、PML 和耦合边界还会改变有效尺度及稳定上限。最可靠的做法是对实际离散矩阵进行谱估计，并通过数值试验验证。

### 5.6.3 时间精度、每波节点数与相位误差

CFL 只回答“是否稳定”，不回答“传播是否准确”。空间分辨率可用每波节点数

$$
N_\lambda=\frac{\lambda}{h}
=\frac{2\pi}{kh}
\tag{5.264}
$$

表示。低阶格式通常可先以 $N_\lambda\geq10$ 作为起点，再根据传播距离、允许相位误差和格式色散曲线增加分辨率。高阶低色散格式可以降低所需节点数，但对网格质量和边界实现更敏感。

时间分辨率可用 $\omega\Delta t$ 或每周期的采样点数衡量。对静止介质中的平面波（理论相速度 $c_{\mathrm{ph}}=c_0$），若数值角频率为 $\omega_h$，相对相位速度误差可写为

$$
e_p=\frac{\omega_h}{kc_0}-1;
\tag{5.265}
$$

存在均匀平均流 $\mathbf u_0$ 时，沿单位波矢量 $\hat{\mathbf k}$ 方向的理论相速度为 $c_{\mathrm{ph}}=c_0+\mathbf u_0\cdot\hat{\mathbf k}$，相应地应将式（5.265）分母替换为 $k(c_0+\mathbf u_0\cdot\hat{\mathbf k})$。经过传播时间 $T$ 后，累计相位差约为 $(\omega_h-\omega)T$。因此，短脉冲局部波形正确并不能保证长时间、多波长传播后的远场相位正确。

此外，在检验能量守恒（尤其是第8章的流固/结构声耦合能量平衡）时，应严格区分二阶波动方程的**广义 Hamiltonian 范数** $\mathcal H_p=\frac12(\dot{\mathbf p}^{\mathrm T}\mathsf M\dot{\mathbf p}+\mathbf p^{\mathrm T}\mathsf K\mathbf p)$（量纲为 $\mathrm{J/s^2}$）与**真实物理声学能量**（量纲为 $\mathrm{J}$）：

$$
E_a=\frac{1}{2}\int_{\Omega_a}\left(\frac{p'^2}{\rho_0c_0^2}+\rho_0|\mathbf u'|^2\right)\mathrm d\Omega,
$$

其中质点振速 $\mathbf u'$ 由线性 Euler 动量方程 $\rho_0\dot{\mathbf u}'=-\nabla p'$ 在各单元 Gauss 积分点上采用梯形法则同步积分求得。在纯声学刚壁腔中两者均守恒，但在结构—声学耦合系统中，唯有与结构机械能 $E_s=\frac12\dot{\mathbf d}^{\mathrm T}\mathbf M_s\dot{\mathbf d}+\frac12\mathbf d^{\mathrm T}\mathbf K_s\mathbf d$ 量纲一致的真实物理声学能量 $E_a$ 才满足总能量 $E_s+E_a=\text{const}$。本项目 `AcousticSolver::physicalEnergy()` 严格采用 Gauss 点质点振速积分计算该物理声学能量。

**验证算例：静止、轴向对流与斜向对流平面波色散及相速度收敛检验（`plane_*`、`convected_*`、`oblique_*`）**

- **算例描述**：在三级系统加密的畸变混合网格周期域上，分别追踪静止介质（$M=0$，理论相速度 $c_{\mathrm{ph}}=1.0$）、轴向平均流（$M_x=0.3$，$c_{\mathrm{ph}}=1.3$）及**非坐标对齐的斜向平均流**（$\mathbf u_0=(0.2,-0.1)$，波矢量与平均流成斜角，$c_{\mathrm{ph}}=1.04$）中的单色行波传播，专项检验数值色散误差（式 5.265）与张量刚度 $\mathsf A=\mathsf I-\mathbf M\otimes\mathbf M$ 中的非对角交叉项 $M_xM_y$。
- **结果与分析**：三类平面波的网格收敛误差与实测相速度列于下表，代表性波形与斜波云图见图5.49—5.50。

| 平面波基准 | 粗网格 $L_2$ | 中网格 $L_2$（阶） | 细网格 $L_2$（阶） | 细网格数值相速度 $c_h$（精确值） |
|---|---:|---:|---:|---|
| 静止介质平面波（$M=0$） | $1.691\%$ | $0.4212\%$（$2.005$） | $0.1050\%$（$2.004$） | $0.99970$（精确 $1.000$） |
| 轴向对流平面波（$M=0.3$） | $3.954\%$ | $0.9772\%$（$2.017$） | $0.2439\%$（$2.002$） | $1.29912$（精确 $1.300$） |
| 斜向对流平面波（$\mathbf U=(0.2,-0.1)$） | $8.973\%$ | $2.1922\%$（$2.033$） | $0.5494\%$（$1.997$） | $1.03996$（精确 $1.040$） |

所有工况均严格呈现二阶空间—时间收敛（阶 $1.997\text{–}2.004$），细网格相速度误差控制在 $0.07\%$ 以内；特别是斜向对流波算例的 $1.997$ 阶收敛与精确相速度 $1.03996$，直接排除了对流交叉导数项 $M_xM_y$ 遗漏或混合时间—空间矩阵符号错误的可能。

![M=0.3 均匀平均流中对流平面波剖面与解析解对比](../validation/figures/convected_medium_line.svg)

**图5.49** $M=0.3$ 均匀平均流中对流行波压力剖面与解析解对比（数值相速度 $1.2991$ vs. 精确 $1.3$，实测收敛阶 $2.002$）。

![斜向平均流对流平面波二维声压云图](../validation/figures/acoustic_oblique_contour.svg)

**图5.50** 斜向平均流 $\mathbf u_0=(0.2,-0.1)$ 中斜平面波二维声压云图（直接验证 $\mathsf A=\mathsf I-\mathbf M\otimes\mathbf M$ 非对角交叉项，细网格相速度 $1.03996$ vs. 精确 $1.04$，实测阶 $1.997$）。

### 5.6.4 完整求解流程

```text
读取节点、原始单元、物理边界、单元背景参数 (rho_0, c_0, u_0) 和声源
默认采用节点中心中位对偶有限体积法（median_dual）；需要对照时可选 finite_element
对每个原始单元构造各顶点的中位对偶子控制体 Omega_(a,e) 和内部对偶面段 Gamma_(a,e)
检查子控制体面积闭合、闭合对偶面矢量和为零以及形函数梯度和 sum(grad N_a)=0
装配对角对偶质量 M、子控制体对流混合项 C 和内部对偶面张量通量刚度 K
按真实物理边界的半边长对偶面通量施加硬壁、振动壁、阻抗、吸收或指定声压条件
按对偶控制体面积装配并归一化体积声源或流致偶极子声源
选择显式中心差分、Newmark 或频域求解
每个时间步更新声压及时间导数，检查残差和声学能量
进行网格、时间步、传播距离、阻抗/多介质界面和人工边界敏感性分析
输出声压、质点振速、频谱和关注位置的时间历程
```

若 $\rho_0$、$c_0$ 或 $\mathbf M$ 随背景流场更新，应在外迭代中重新组装受影响系数。不能在材料或平均流改变后仍使用旧的 $\mathsf M$、$\mathsf C$ 和 $\mathsf K$。

### 5.6.5 分层验证与常见错误

建议按以下顺序验证：

1. **几何与插值**：对偶子控制体面积闭合、节点对偶面积总和、闭合控制体有向面积和为零、正雅可比、形函数单位分解和常声压零梯度；
2. **静止波动解**：一维或二维平面波及刚性矩形腔模态的波速、频率和幅值；
3. **硬壁、阻抗与多介质界面**：刚性壁面全反射、有限阻抗边界的解析反射系数 $R=(Z-\rho_0c_0)/(Z+\rho_0c_0)$ 以及双介质声阻抗跃变面的解析透射/反射系数；
4. **振动壁面与点源辐射**：法向加速度边界驱动的解析声压以及二维柱面点源辐射与多普勒效应；
5. **吸收边界**：不同入射角下的反射，以及增大计算域的参考解；
6. **平均流对流**：顺流和逆流声速、波长及群速度，并用非轴向平均流和斜平面波检查张量交叉项；
7. **时间收敛**：统一空间网格下减小时间步，区分时间误差与空间误差；
8. **长距离色散**：比较多个传播距离后的相位和包络；
9. **矩阵与能量**：检查 $\mathsf M$ 对角质量、内部对偶面通量守恒、畸变 Q4 刚度非对称性与 CST 对称性、混合对流矩阵的非对称性、边界阻尼符号和无耗散系统的能量变化；
10. **FVM 与 FEM 对照**：验证 CST 上节点中心对偶 FVM 与 $P_1$ 有限元逐系数等价，并分别报告一般畸变 Q4 的两类格式结果。

归一化离散残差可写为

$$
\eta_R=
\frac{\|\mathbf F-\mathsf M\ddot{\mathbf p}
-\mathsf C\dot{\mathbf p}-\mathsf K\mathbf p\|_2}{F_{\mathrm{ref}}},
\tag{5.266}
$$

同时还应检查声压增量、界面通量和目标测点响应。静止、无源、无耗散声场的离散能量可用

$$
E_a=\frac12\int_\Omega
\left(\frac{p'^2}{\rho_0c_0^2}+\rho_0|\mathbf u'|^2\right)\mathrm d\Omega
\tag{5.267}
$$

构造参考指标。显式格式在稳定范围内仍可能出现周期性能量振荡，应区分正常的时间离散误差与失稳增长。

常见实现错误包括：

- 把马赫数矢量 $\mathbf M$ 与质量矩阵 $\mathsf M$ 混用；
- 在 $\nabla\cdot\mathbf M\ne0$ 时仍直接使用式（5.230）；
- 形函数梯度遗漏雅可比转置，或单元节点方向不一致；
- 将混合对流矩阵 $\mathsf C$ 当成必然耗散的物理阻尼；
- 吸收边界时间项符号错误，使耗散变为能量输入；
- 含切向平均流时遗漏 $\mathsf A\nabla p'$ 中的交叉导数；
- 二阶时间导数用中心差分，却用一阶后差处理其他时间项并仍声称整体二阶；
- $\beta=0$ 时忽略非对角 $\mathsf C$，误以为不需要求解线性系统；
- 只按静止声速选择含平均流问题的时间步；
- 只检查是否发散，不检查相位、反射和网格收敛。

### 5.6.6 声学求解器数值验证总览

本项目通过 `make validate-acoustic`（34 组验证算例）、`make validate-coupling-complex`（斜向对流全吸收验证）与 `make cylinder-aeolian`（圆柱风鸣音）全面验证了节点中心中位对偶声学求解器（数据归档于 `validation/acoustic*_metrics.csv` 与 `validation/cylinder_aeolian.md`），全套算例均满足子控制体面积闭合 $\le 1.78\times10^{-15}$、闭合对偶面积矢量和 $\le 4.44\times10^{-16}$ 以及梯度单位分解 $\le 2.25\times10^{-14}$。各算例配置与结果分析已分布于本章各节，索引如下：

| 验证算例族 | 所在章节与图表 | 检验的核心物理与离散机制 | 关键量化指标 |
|---|---|---|---|
| FVM vs. FEM 同网格对照（7 组） | 第5.2.5节（图5.38） | CST 等价性证明与畸变混合/Q4 对偶精度对比 | CST 误差 $1.00\times10^{-13}$；混合/Q4 上 FVM 略优于 FEM |
| `two_medium_*`（双介质界面） | 第5.2.6节（图5.39） | 节点共享通量自然界面 Fresnel 透反射（$Z_1=1,Z_2=3$） | $R=0.4978$（误差 $0.45\%$），$T=1.4971$（误差 $0.19\%$） |
| `cavity_*` / `piston_*` | 第5.4.1节（图5.40—5.41） | 硬壁模态与法向加速度振动活塞行波辐射 | 腔体 $L_2=0.0628\%$（阶 $2.239$）；活塞 $L_2=1.594\%$（阶 $2.016$） |
| `impedance_*` / `absorbing` vs. `rigid` | 第5.4.2节（图5.42—5.43） | 有限阻抗同相/反相反射与匹配吸收边界耗散 | $R=+0.4947/-0.3330$；吸收反射比 $0.235\%$ vs. 刚壁 $99.56\%$ |
| `complex_acoustic_oblique_absorbing` | 第5.4.3节 | 斜向平均流吸收边界与切向刚度项 | 多普勒波长比误差 $1.10\%$ |
| `radiation_*` | 第5.5.3节（图5.44—5.45） | 单极子柱面扩散与对流多普勒 | 衰减比误差 $0.21\%$，多普勒误差 $0.89\%$ |
| `cylinder_aeolian` | 第5.5.4节（图5.46—5.48） | 流致偶极子与圆柱涡街风鸣音 | $St=0.1628$，横/轴向幅值比 $36.94$ |
| `plane_*` / `convected_*` / `oblique_*` | 第5.6.3节（图5.49—5.50） | 静止、轴向与斜向对流平面波色散及交叉导数项 | 细网相速度误差 $<0.07\%$，实测收敛阶 $1.997\text{–}2.004$ |

## 本章小结

节点中心中位对偶有限体积声学算法把声压存储在网格顶点，把背景介质参数存储在原始单元，围绕每个节点构造由相邻单元边中点与单元中心围成的对偶控制体 $\Omega_a$，直接在 $\Omega_a$ 上积分对流波动方程并通过高斯散度定理得到对偶面通量。集中声学质量为 $g_a=\sum_{e\in\mathcal E_a}|\Omega_{a,e}|/(\rho_{0e}c_{0e}^2)$；扩散项与二阶马赫数项统一为内部对偶面通量 $K_{ab}^e=-\int_{\Gamma_{a,e}}\rho_{0e}^{-1}(\mathsf A_e\nabla N_b)\cdot\mathbf n\,\mathrm d\Gamma$；混合时间—空间项为子控制体积分 $C_{ab}^{e,\mathrm{conv}}=\int_{\Omega_{a,e}}2(\rho_{0e}c_{0e})^{-1}\mathbf M_e\cdot\nabla N_b\,\mathrm d\Omega$。与之对照，取消对偶控制体并在原始单元上以共享节点形函数加权求积的格式数学上属于 $P_1/Q_1$ Galerkin 有限元法，并非有限体积法；CST 上两者因 $\int_{\Gamma_{a,e}}\mathbf n\,\mathrm d\Gamma=-A_e\nabla N_a$ 逐系数等价，而对包括规则矩形在内的双线性四边形单元，两者刚度系数即已不同（且一般畸变四边形下对偶 FVM 刚度可能非对称），但加密网格时均二阶收敛于同一连续解。

显式中心差分简单高效，但受 CFL 条件限制；Newmark 方法可统一处理一阶和二阶时间导数，并转化为新时间层声压的有效刚度系统；稳态简谐问题则可直接在频域求解。

静止硬壁对应零自然通量，振动壁由法向加速度给定 Neumann 通量，有限阻抗和吸收边界按真实边界半边长产生对角时间导数阻尼项。含平均流和切向导数时，应保留完整张量通量及边界切向刚度，不能直接套用坐标对齐的简化公式。

体积声源分为质量注入产生的单极子和非定常外力产生的偶极子。离散时用固定宽度的归一化空间分布在对偶控制体上积分，使总源强与网格无关；偶极子载荷还需扣除离散残余的单极子分量。

正三角形网格的色散关系给出了特定稳定上限，其他单元参考值只适用于相应规则网格和格式。可靠声学计算还必须检查每波节点数、相位误差、边界反射、阻抗/多介质透反射和网格—时间步收敛。

## 习题

1. 从式（5.227）出发，说明 $\mathbf M=0$ 时如何恢复经典波动方程。
2. 在 $\nabla\cdot\mathbf M=0$ 条件下推导式（5.229），并列出变马赫数时可能遗漏的项。
3. 证明 $\mathsf A=\mathsf I-\mathbf M\otimes\mathbf M$ 的特征值为 $1$、$1$ 和 $1-|\mathbf M|^2$，讨论近声速时的数值困难。
4. 从对偶控制体积分推导集中声学质量式（5.233），验证总对偶面积闭合 $\sum_aV_a=|\Omega|$，并讨论扭曲四边形为何不能直接取 $A_e/4$。
5. 将式（5.231）代入式（5.236），写出节点 $a$ 对任意邻节点 $b$ 的一阶时间导数系数，并说明其为何不是物理阻尼。
6. 展开对偶面通量刚度式（5.235），验证内部共享对偶面上相邻两控制体通量大小相等、方向相反的局部守恒性质，并讨论一般畸变四边形刚度为何可能非对称。
7. 证明常应变三角形满足 $\int_{\Gamma_{a,e}}\mathbf n\,\mathrm d\Gamma=-A_e\nabla N_a$，并由此说明为什么 CST 上节点中心对偶 FVM 与 $P_1$ 有限元的域内系数逐项等价，而原单元形函数加权法本身仍属于有限元而非有限体积法。
8. 推导式（5.242），讨论 $\mathsf C$ 非对角时显式格式为什么仍需线性求解。
9. 从 Newmark 假设推导式（5.246）—（5.250），并说明初始二阶导数如何确定。
10. 推导频域方程式（5.252），讨论对流和阻抗对矩阵性质的影响。
11. 从线性 Euler 方程推导振动壁条件式（5.254），说明法向符号。
12. 从 $p'=Z u_n'$ 推导阻抗条件式（5.255），并证明 $Z=\rho_0c_0$ 对应平面波吸收边界。
13. 从含质量源和体积力的线性化方程推导式（5.258c）；说明偶极子载荷为什么需要零单极子修正，并证明式（5.258f）修正后 $\sum_aF_a=0$。
14. 将平面波式（5.260）代入正三角形离散式（5.259），推导色散关系式（5.261）。
15. 证明式（5.261）在时间和空间步长趋近于零时恢复 $\omega^2=c_0^2(k_x^2+k_y^2)$。
16. 说明为什么 $Co<1$ 不是所有网格和时间格式的普适稳定条件，并比较表中各单元的参考上限。
17. 对含平均流的介质，为什么稳定时间步应考虑 $|\mathbf u_0|+c_0$？这与频域绝对稳定性有何区别？
18. 设计一个平面波数值色散试验，分别估计空间步长和时间步长对相位误差的贡献。
19. 设计吸收边界验证方案，至少包含正入射、斜入射和更大计算域参考解。
20. 为什么静止无耗散系统中的能量振荡不一定意味着失稳？应如何区分误差与指数增长？
21. 编写声学求解器的实现检查表，覆盖几何、形函数、矩阵装配、边界、时间推进、稳定性和色散验证。

## 延伸阅读

1. Tam, C. K. W., and Webb, J. C. Dispersion-relation-preserving finite difference schemes for computational acoustics. *Journal of Computational Physics*, 1993, 107: 262–281.
2. Tam, C. K. W. Computational aeroacoustics: issues and methods. *AIAA Journal*, 1995, 33: 1788–1796.
3. Newmark, N. M. A method of computation for structural dynamics. *Journal of the Engineering Mechanics Division, ASCE*, 1959, 85(3): 67–94.
4. Hughes, T. J. R. *The Finite Element Method: Linear Static and Dynamic Finite Element Analysis*. Dover, 2000.
5. Eymard, R., Gallouët, T., and Herbin, R. Finite volume methods. In *Handbook of Numerical Analysis*, Vol. 7, North-Holland, 2000: 713–1020.
6. Berenger, J. P. A perfectly matched layer for the absorption of electromagnetic waves. *Journal of Computational Physics*, 1994, 114: 185–200.
7. Fahy, F. J., and Gardonio, P. *Sound and Structural Vibration: Radiation, Transmission and Response*. 2nd ed., Academic Press, 2007.
