# 第3章（续）多相流与 VOF、多流体和颗粒模型

多相流关注不同相之间的界面、相对运动和相间质量—动量—能量交换。它可以在压力基有限体积框架中求解，但需要增加体积分数、颗粒轨迹等方程和相应的界面或相间模型。

本章依次介绍 VOF、代数滑移、Euler–Euler 和 Euler–Lagrange 模型。公式编号保留原稿，以便与配套讲义和验证资料对照。多组分输运与化学反应（第3.11—3.12节）见第3章的下一个文档 `Chap3-3-SIMPLE-scheme-multispecies.md`。

## 3.8 多相流与 VOF 模型

### 3.8.1 多相流型与模拟方法

常见气液流型包括：

- **泡状流**：小气泡分散在连续液体中；
- **液滴流**：小液滴分散在连续气体中；
- **弹状流**：气泡聚集成较大的气团，气液呈块状交替分布；
- **环状流**：液体在壁面形成液膜，气体主要在中部流动；
- **分层流和自由表面流**：互不相溶的流体由较清晰的界面分隔。

流型取决于流量、物性、管径、重力和历史发展过程，工程中常用流型图作初步判断。相应的数值方法包括经验关联、拉格朗日颗粒追踪、代数滑移、多流体、离散元及全耦合界面解析方法。选择模型时，首先要判断相界面是否需要且能够被网格解析。

### 3.8.2 VOF 的适用范围与体积分数

流体体积函数（Volume of Fluid，VOF）方法适用于具有清晰界面的互不相溶流体，例如自由表面、溃坝、射流破裂和大气泡运动。当气泡或液滴远小于控制体、数量众多且界面无法逐个解析时，VOF 不再合适。

定义第 $k$ 相的指示函数 $\chi_k$：该相占据的位置为1，其余位置为0。单元 $V_P$ 中的体积分数为

$$
C_k(V_P)=\frac1{V_P}\int_{V_P}\chi_k(\mathbf x)\,\mathrm dV,
\qquad
\sum_{k=1}^{N_{\mathrm{phase}}}C_k=1.
\tag{5.94}
$$

因此，

$$
C_k=\begin{cases}
0, & \text{单元内不含第 }k\text{ 相},\\
1, & \text{单元被第 }k\text{ 相充满},\\
0<C_k<1, & \text{单元包含相界面}.
\end{cases}
\tag{5.95}
$$

每个相的体积分数满足

$$
\frac{\partial C_k}{\partial t}
+\nabla\cdot(C_k\mathbf U)=S_{C_k},
\tag{5.96}
$$

其中 $S_{C_k}$ 可表示相间传质等体积分数源项。无源且速度散度为零时，式（5.96）也可写为 $\partial C_k/\partial t+\mathbf U\cdot\nabla C_k=0$。

### 3.8.3 混合物控制方程与表面张力

VOF 假设同一单元内各相共享速度和压力，只求解一组混合物动量方程：

$$
\frac{\partial\rho_m\mathbf U}{\partial t}
+\nabla\cdot(\rho_m\mathbf U\otimes\mathbf U)
=-\nabla p+\nabla\cdot\boldsymbol\tau
+\mathbf F_T+\rho_m\mathbf g,
\tag{5.97}
$$

其中常用体积分数加权物性为

$$
\rho_m=\sum_kC_k\rho_k,
\qquad
\mu_m=\sum_kC_k\mu_k.
\tag{5.98}
$$

不可压缩、无相间净质量生成时，混合物连续性方程为 $\nabla\cdot\mathbf U=0$。能量方程可写为

$$
\frac{\partial\rho_mh_m}{\partial t}
+\nabla\cdot(\rho_m\mathbf Uh_m)
=\nabla\cdot(\lambda_m\nabla T)+q,
\tag{5.99}
$$

并满足体积平均关系 $\rho_mh_m=\sum_kC_k\rho_kh_k$。因此，比焓和比热容若按单位质量定义，应采用质量加权，而不能在所有情况下都直接使用体积分数算术平均。导热系数等输运物性的混合规则还取决于界面形态和热流方向。

连续表面力（CSF）模型把表面张力写成界面附近的体积力：

$$
\mathbf F_T=\sigma\kappa\mathbf n\delta_s,
\qquad
\mathbf n=\frac{\nabla C}{|\nabla C|},
\qquad
\kappa=-\nabla\cdot\mathbf n,
\qquad
\delta_s\approx|\nabla C|.
\tag{5.100}
$$

于是 $\mathbf F_T\approx\sigma\kappa\nabla C$。曲率估计、法向计算和界面涂抹会影响寄生流等数值误差，通常需要适当的光滑和界面锐化。

### 3.8.4 体积分数的有限体积方程

对固定单元离散式（5.96），得到

$$
\frac{C_{k,P}^{n+1}-C_{k,P}^n}{\Delta t}V_P
+\sum_{f\in\mathcal F_P}C_{k,f}Q_f
=V_PS_{C_k,P},
\qquad
Q_f=\mathbf U_f\cdot\mathbf A_f.
\tag{5.101}
$$

关键问题是如何构造界面体积分数 $C_{k,f}$。普通一阶迎风虽然有界，但会把界面迅速抹平；无约束的高阶格式又可能产生 $C_k<0$ 或 $C_k>1$。VOF 通量格式必须同时考虑守恒、有界性、低数值扩散和界面锐度。

时间步还受到体积分数库朗数限制：

$$
Co_f=\frac{|Q_f|\Delta t}{V_P}.
\tag{5.102}
$$

部分显式界面格式以 $Co<1$ 为基本要求，实际计算常采用更小的时间步以控制界面误差。

### 3.8.5 代数界面捕捉与 CICSAM

代数方法不重构界面的几何形状，而是直接用相邻单元的体积分数构造式（5.101）中的界面值 $C_f$。除 Downwind、STACS 等格式外，CICSAM（Compressive Interface Capturing Scheme for Arbitrary Meshes）是任意网格上常用的压缩界面捕捉方法。本节先说明“压缩”的含义，再给出 CICSAM 的归一化变量构造，最后说明本程序（`src/flow/multiphase/VofModel.hpp` 与 `MultiphaseModel.cpp` 中的 `VofModel::solve`）采用的具体步骤和时间推进。下面只写某一相的体积分数 $C$，省略相下标。

#### 1. 供体、受体与“压缩”的含义

沿面 $f$ 体积通量 $Q_f$ 的方向，把上游一侧的单元称为供体 $D$，下游一侧的单元称为受体 $A$，再往上游的单元记为 $U$（图3.8-1）。一个时间步内穿过该面的相体积为 $Q_fC_f\Delta t$，所以界面保持锐利还是被抹平，完全取决于 $C_f$ 在 $C_D$ 与 $C_A$ 之间如何取值：

- **迎风** $C_f=C_D$：永远有界，但数值扩散最大，界面被持续抹平；
- **下风** $C_f=C_A$：把受体单元尽快“填满”，界面最锐利。但无约束的下风可能使供体送出的体积超过它所含的体积，导致 $C<0$ 或 $C>1$，纯下风格式本身也不稳定；
- **中心或高阶插值**：光滑区精度高，但在界面处会产生过冲和欠冲。

![UDA 三单元模板与界面值的取值范围](figures/chap3-2/vof-01-uda-stencil.svg)

**图3.8-1** 供体—受体（Donor–Acceptor）模板。$C_f$ 被限制在 $[C_D,C_A]$ 内以保证有界；压缩格式在这个范围内尽量靠近 $C_A$，使界面变陡。

压缩格式的思路是：先用有界性把 $C_f$ 限制在 $[C_D,C_A]$ 内，再在这个范围内尽量向 $C_A$ 靠近。靠近多少，取决于供体在一个（子）时间步内能够送出多少体积（Courant 数），也取决于界面相对流动的取向。

#### 2. 归一化变量与 HYPER-C、UQ 格式

在非结构网格上，面的上游并不存在真正的“远上游单元”。因此用供体处的梯度外推出一个虚拟的 $C_U$，使 $U,D,A$ 三点沿 $\mathbf d$ 方向等距：

$$
C_U=\mathrm{clamp}\!\big(C_A-2\nabla C_D\cdot\mathbf d,\ 0,\ 1\big),
\qquad
\mathbf d=\mathbf x_A-\mathbf x_D .
\tag{5.106a}
$$

归一化变量定义为

$$
\widetilde C=\frac{C-C_U}{C_A-C_U},
\qquad
\widetilde C_U=0,\qquad \widetilde C_A=1.
\tag{5.103}
$$

当 $C_U$ 取式（5.106a）且不被截断时，$\widetilde C_D=1-\dfrac{C_A-C_D}{2\nabla C_D\cdot\mathbf d}$：体积分数沿 $\mathbf d$ 线性变化时 $\widetilde C_D=0.5$；$\widetilde C_D\le0$ 或 $\widetilde C_D\ge1$ 表示 $D$ 是局部极值或分布非单调。这两种情形下界面值直接取迎风值 $\widetilde C_f=\widetilde C_D$，不再压缩。

归一化界面值 $\widetilde C_f$ 的有界性要求（Gaskell–Lau 的对流有界性准则，加上 Leonard 对显式时间推进的 Courant 数修正）是：当 $0<\widetilde C_D<1$ 时，$\widetilde C_f$ 位于迎风 $\widetilde C_D$ 与下风 1 之间，并且不超过 $\widetilde C_D/Co_D$。后一个上界来自显式推进下供体单元新值不越界的条件，其中 $Co_D$ 是供体单元的出流 Courant 数。在归一化变量图（NVD，图3.8-2）上，满足这些条件的曲线都落在由迎风线与 $\widetilde C_f=1$ 围成的有界区域内。HYPER-C 取该准则允许的最大值，因此压缩性最强：

$$
\widetilde C_{f,\mathrm{HYPER-C}}=
\begin{cases}
\widetilde C_D, & \widetilde C_D\le 0\ \text{或}\ \widetilde C_D\ge 1,\\[2pt]
\min\left(1,\dfrac{\widetilde C_D}{Co_D}\right), & 0<\widetilde C_D<1.
\end{cases}
\tag{5.104}
$$

![归一化变量图（NVD）](figures/chap3-2/vof-02-nvd.svg)

**图3.8-2** 归一化变量图（$Co_D=0.3$）。蓝色区域为满足有界性的 $\widetilde C_f$；HYPER-C 贴着该区域的上边界，压缩最强；UQ 更光滑；CICSAM 的面值落在两条曲线之间的橙色带内。

但界面与流动方向接近平行时，过强的压缩会把界面压成台阶或锯齿。CICSAM 因此在 HYPER-C 与较光滑的 ULTIMATE–QUICKEST（UQ）格式之间切换：

$$
\widetilde C_{f,\mathrm{UQ}}=
\begin{cases}
\widetilde C_D, & \widetilde C_D\le 0\ \text{或}\ \widetilde C_D\ge 1,\\[2pt]
\min\!\left(\dfrac{8Co_D\widetilde C_D+(1-Co_D)(6\widetilde C_D+3)}{8},\ \widetilde C_{f,\mathrm{HYPER-C}}\right), & 0<\widetilde C_D<1.
\end{cases}
$$

$Co_D\to0$ 时，UQ 退化为 QUICK 的归一化形式 $\widetilde C_f=(3+6\widetilde C_D)/8$，被 HYPER-C 封顶以保持有界。

#### 3. 按界面取向混合

界面是否“平行于流动”，用界面法向与两个单元中心连线 $\mathbf d$ 的夹角 $\theta_f$ 判断（图3.8-3）：

$$
\widetilde C_{f,\mathrm{CICSAM}}
=\gamma_f\widetilde C_{f,\mathrm{HYPER-C}}
+(1-\gamma_f)\widetilde C_{f,\mathrm{UQ}},
\tag{5.105}
$$

$$
\gamma_f=\min\left(k_\gamma\frac{1+\cos2\theta_f}{2},1\right)
=\min\left(k_\gamma\cos^2\theta_f,1\right),
\qquad
\cos\theta_f=\frac{|\mathbf d\cdot\mathbf n|}{|\mathbf d||\mathbf n|}.
\tag{5.106}
$$

其中 $\mathbf n=\nabla C_D/|\nabla C_D|$ 垂直于界面，$k_\gamma$ 常取1（程序参数 `cicsam_k`，缺省 1）；$k_\gamma=0$ 时退化为 UQ。（程序中 $|\nabla C_D|<10^{-15}$ 时取 $\gamma_f=0$。）

- $\theta_f\to0$（$\mathbf n\parallel\mathbf d$）：界面**垂直于**流动，$\gamma_f\to1$，取最大压缩的 HYPER-C；
- $\theta_f\to90^\circ$（$\mathbf n\perp\mathbf d$）：界面**平行于**流动，$\gamma_f\to0$，取光滑的 UQ。

![界面取向与混合因子](figures/chap3-2/vof-03-gamma-orientation.svg)

**图3.8-3** 界面取向与混合因子。(a)—(c) 中 $\mathbf d$ 为供体 $D$ 指向受体 $A$ 的中心连线，$\mathbf n$ 为界面法向；(d) 给出 $\gamma_f$ 随 $\theta$ 的变化，$k_\gamma>1$ 会使更大的夹角范围内取满压缩。

#### 4. 反归一化与有界性

得到 $\widetilde C_f$ 后，需要变换回 $C_f$。程序没有直接用 $C_f=C_U+\widetilde C_f(C_A-C_U)$，而是改写为 $D$ 与 $A$ 之间的线性组合：

$$
\beta_f=\mathrm{clamp}\!\left(\frac{\widetilde C_f-\widetilde C_D}{1-\widetilde C_D},\,0,\,1\right),
\qquad
C_f=(1-\beta_f)\,C_D+\beta_f\,C_A .
\tag{5.106b}
$$

这是因为 $C_A-C_D=(1-\widetilde C_D)(C_A-C_U)$，所以 $\beta_f$ 就是 $C_f$ 从 $C_D$ 走向 $C_A$ 的比例：$\beta_f=0$ 为迎风，$\beta_f=1$ 为下风。由于 $\beta_f\in[0,1]$，$C_f$ 必位于 $C_D$ 与 $C_A$ 之间，有界性得以保证；当 $|C_A-C_U|\le10^{-12}$ 时也直接取迎风。梯度 $\nabla C_D$ 采用求解器的 `gradient` 格式。

综合起来，单个内部面的面值构造按下列步骤进行：

1. 由 $Q_f$ 的符号确定 $D$、$A$，计算 $\mathbf d=\mathbf x_A-\mathbf x_D$；
2. 由式（5.106a）得到 $C_U$，由式（5.103）得到 $\widetilde C_D$；
3. 若 $|C_A-C_U|\le10^{-12}$ 或 $\widetilde C_D\notin(0,1)$，取 $C_f=C_D$（迎风）并结束；
4. 用供体出流 Courant 数 $Co_D$ 计算 $\widetilde C_{f,\mathrm{HYPER-C}}$ 和 $\widetilde C_{f,\mathrm{UQ}}$；
5. 由式（5.106）求 $\gamma_f$，由式（5.105）混合；
6. 由式（5.106b）反归一化，得到 $C_f$，通量为 $Q_fC_f$。

#### 5. 显式子步推进

体积分数方程在每个 SIMPLE 外迭代中**从时间步初值 $C^n$ 重新推进**，使用当前外迭代得到的体积通量 $Q_f=\mathbf U_f\cdot\mathbf A_f$（由质量通量除以界面密度得到，已满足离散连续性）。这样当外迭代收敛时，$C^{n+1}$ 与最终通量完全一致，不会因 $C$ 与 $Q_f$ 不同步而产生体积误差。

由于采用显式推进，时间步被拆成 $N_{\rm sub}$ 个子步：

$$
Co_{\max}=\max_P\frac{\Delta t\sum_{f:\,Q_f\text{ 流出 }P}|Q_f|}{V_P},\qquad
N_{\rm sub}=\min\Big(200,\ \max\Big(1,\Big\lceil\frac{Co_{\max}}{\max(Co_{\rm VOF},0.05)}\Big\rceil\Big)\Big),
\tag{5.106c}
$$

其中 `vof_max_courant` $=Co_{\rm VOF}$（缺省 $0.25$，溃坝算例取 $0.2$）。每个子步 $\Delta t_s=\Delta t/N_{\rm sub}$，通量在整个时间步内冻结，$\nabla C$ 则在每个子步开始时重新计算：

$$
C_P^{s+1}=C_P^{s}-\frac{\Delta t_s}{V_P}\sum_fQ_f\,C_f^{s},\qquad s=0,\dots,N_{\rm sub}-1 .
$$

第2小节中的 $Co_D=\Delta t_s\sum Q_{\rm out}/V_D$ 即供体单元在**子步**内的出流库朗数（下限 $10^{-6}$）。由于子步把 $Co_D$ 限制在 $Co_{\rm VOF}$ 以下，HYPER-C 的上界 $\widetilde C_D/Co_D$ 通常较大，压缩作用因此较强。

每个子步结束后对 $C$ 做 $[0,1]$ 截断，仅作为舍入级的保险；CICSAM 面值本身保证有界，溃坝算例的液相体积守恒误差为 $2.4\times10^{-15}$，说明截断并未实质性起作用。壁面不可穿透边界的 $Q_f=0$，开边界出流取单元值、入流取给定边界值。这一步长限制只作用于体积分数子步，不限制动量—压力耦合的时间步；但流场时间步仍需足够小以分辨界面运动。

#### 6. 一维检验与本实现的限制

图3.8-4 用上述公式计算一维常速输运：$Co=0.25$，初值为阶跃，输运 140 步（35 个单元）。一维时 $\mathbf n\parallel\mathbf d$，$\gamma_f\equiv1$，CICSAM 即 HYPER-C。

![一维阶跃输运中三种格式的界面厚度](figures/chap3-2/vof-04-1d-step.svg)

**图3.8-4** 一维阶跃输运。一阶迎风使 $0.05<C<0.95$ 的单元数达到 17 个；UQ 仍有 5 个；CICSAM 在该理想情形下保持阶跃不被抹平（0 个）。该图用于说明压缩的作用；二维旋转、剪切流中的界面由于取向变化，实际厚度约为 $1\text{–}2$ 个单元（见第3.8.9节）。

本实现的限制是：

- 体积分数的传输是一阶时间精度的显式子步，空间上是 CICSAM 的有界压缩格式；没有实现 PLIC 几何重构（第3.8.6节），因此界面在几何上约保持 $1\text{–}2$ 个单元厚度，不能保证对旋转或剪切界面的形状保持；
- 子步显式推进使体积分数方程不能使用大于 $Co_{\rm VOF}\times N_{\rm sub}$ 的时间步而不付出子步代价，对高速流动要么减小 $\Delta t$，要么接受更多子步。

### 3.8.6 几何界面重构：SLIC 与 PLIC

几何方法把一个时间步分成“重构”和“输运”两步。**重构**：在每个混合单元（$0<C_k<1$）内用简单的几何体表示界面，使其一侧的相体积等于已知的 $C_kV_P$；**输运**：把重构的界面随流动平移，直接计算一个时间步内穿过每个单元面的相体积，并更新 $C_k$。由于通量是几何体积，而不是由邻近单元值插值得到，所以不会出现代数格式那样的界面涂抹；误差主要来自重构。

$C_k=0$ 或 $1$ 的单元不含界面，不需要重构。

#### 1. SLIC：与坐标轴平行的界面

SLIC（Simple Line Interface Calculation，Noh 和 Woodward，1976）用与某一坐标轴平行的直线（三维为平面）近似混合单元内的界面：根据相邻单元的体积分数判断流体位于该单元的哪一侧，以及界面取水平还是竖直，再让该侧的面积等于 $C_kV_P$。输运时对各个坐标方向分步推进，每一步中界面与扫描方向或垂直或平行，面通量就是一个矩形的面积，因此实现很简单（图3.8-5b）。

它的缺点也来自这一点：界面方向只能取少数几个（二维为4个），斜向界面呈阶梯状；法向信息很差，不能用来计算曲率；各方向的分步推进还会带来方向性误差。因此它主要用于历史和教学，实际计算多用 PLIC。

#### 2. PLIC：任意方向的分段线性界面

PLIC（Piecewise Linear Interface Calculation，Youngs，1982）在每个混合单元内用一段任意方向的直线（二维）或一块平面（三维）表示界面（图3.8-5c）：

$$
\mathbf n\cdot\mathbf x=d,
\qquad
\mathbf n\approx-\frac{\nabla C}{|\nabla C|},
\tag{5.107}
$$

法向 $\mathbf n$ 指向第 $k$ 相之外。

![同一圆形界面的 SLIC 与 PLIC 重构](figures/chap3-2/vof-05-slic-plic.svg)

**图3.8-5** 同一圆弧界面（虚线）在 $5\times5$ 网格上的重构。(a) 精确的单元体积分数；(b) SLIC，这里取与法向主导分量垂直的轴向界面，作为简化示意；(c) PLIC，法向由 Sobel 型 $3\times3$ 加权梯度估计，每个混合单元一段直线。各混合单元的面积均与 (a) 中的 $C$ 一致。

每个混合单元的 PLIC 重构分为两步：

**法向估计。** 需要由周围单元的 $C$ 估计 $\mathbf n$。结构网格上常用 Youngs 的 $3\times3$ 加权差分；非结构网格可用 Green–Gauss 或最小二乘梯度，必要时先对 $C$ 做 1–2 次光滑再求梯度（本程序计算表面张力时也这样做）。Youngs 法向对一般界面只有一阶精度；ELVIRA、LVIRA 等最小化重构误差的方法以及高度函数法可以达到二阶。法向误差是 PLIC 最主要的误差来源。

**平面位置。** 给定 $\mathbf n$ 后，$\mathbf n\cdot\mathbf x\le d$ 一侧的相体积 $V_k(d)$ 是 $d$ 的单调不减函数。令 $d_{\min},d_{\max}$ 分别为单元各顶点上 $\mathbf n\cdot\mathbf x_v$ 的最小、最大值，则 $d\in[d_{\min},d_{\max}]$，并在这个区间内求根，使

$$
V_k(d)=C_kV_P
$$

（图3.8-6a）。把顶点的 $\mathbf n\cdot\mathbf x_v$ 按大小排序，$V_k(d)$ 在相邻顶点之间是 $d$ 的低次多项式（二维为二次，三维为三次），因此二分法、割线法或 Brent 法都能稳定求根。二维笛卡尔网格上还有解析关系（Scardovelli 和 Zaleski，2000）：令单元归一化为单位正方形，法向分量按坐标缩放；$m_1\le m_2$ 为 $|n_x|,|n_y|$ 归一化到和为 1 后的较小者和较大者，$\alpha=(d-d_{\min})/(d_{\max}-d_{\min})\in[0,1]$，则

$$
C(\alpha)=
\begin{cases}
\dfrac{\alpha^2}{2m_1m_2}, & 0\le\alpha<m_1,\\[6pt]
\dfrac{\alpha-m_1/2}{m_2}, & m_1\le\alpha<m_2,\\[6pt]
1-\dfrac{(1-\alpha)^2}{2m_1m_2}, & m_2\le\alpha\le1,
\end{cases}
\tag{5.107a}
$$

三个分支分别对应界面把单元切成三角形、梯形、以及被切掉一个三角形的五边形；已知 $C$ 时按分支反解 $\alpha$ 即可，不需要迭代。

![PLIC 求平面位置与相体积通量](figures/chap3-2/vof-06-plic-flux.svg)

**图3.8-6** PLIC 的两个几何计算。(a) 沿 $\mathbf n$ 的坐标轴上标出 $d_{\min},d_{\max}$ 与满足 $V_k(d)=C_kV_P$ 的 $d$；(b) 面 $f$ 的输运多面体 $S$（虚线）与重构相区 $\Omega_k$ 的交（深紫色）就是该时间步穿过面的第 $k$ 相体积。

#### 3. 相体积通量的几何计算

界面重构后，一个时间步内穿过面 $f$ 的第 $k$ 相体积由供体单元内的输运多面体与重构相区的交集确定。设 $S_f$ 为以面 $f$ 为一个底面、沿面法向速度向上游回溯 $u_f\Delta t$ 所扫出的多面体，则（近似）

$$
C_{k,f}\,Q_f\Delta t=\big|S_f\cap\Omega_k\big|,
$$

其中 $\Omega_k$ 是供体单元内重构出的第 $k$ 相区域（图3.8-6b）。$S_f$ 必须全部位于供体单元内，所以要求 $Co_f=Q_f\Delta t/V_P<1$。得到通量后，按式（5.101）更新各单元的 $C_k$。

- **分裂推进（结构网格）**：各坐标方向交替扫描，每个方向上 $S_f$ 是矩形，交集面积容易计算。每个方向子步之后，$C_k$ 都要用该方向的速度散度修正，否则总体积不守恒，也可能越界；
- **非分裂推进（任意网格）**：对每个面构造 $S_f$，一次完成所有面的通量。三维任意多面体需要做多面体与半空间的切割，并用散度定理计算体积。isoAdvector（Roenby 等，2016）则用顶点插值后 $C$ 场的等值面重构界面，再按界面扫过该面的时间历程计算面通量，适用于任意网格；
- 两种方式都需要邻域单元的体积分数来估计法向，并行计算时要交换幽灵单元的 $C_k$。

#### 4. 与代数方法的比较

| 比较项 | 代数方法（CICSAM 等） | 几何方法（PLIC） |
|---|---|---|
| 面通量来源 | 单元值与梯度的归一化插值 | 输运多面体与重构相区的几何求交 |
| 界面厚度 | 约 $1\text{–}2$ 个单元 | 重构界面本身无厚度，混合单元内是一段直线或一块平面 |
| 守恒与有界 | 由 NVD 有界性约束与子步 Courant 数控制 | 单个面的相体积不超过供体所含；需要 $Co_f<1$，并处理多个面的扫掠区重叠 |
| 任意网格 | 容易，只需面、梯度与单元中心 | 三维多面体切割复杂，需要处理退化几何与浮点鲁棒性 |
| 法向与曲率 | 需要另外计算 | 同样需要；重构的界面片在单元之间不连续，不能直接求曲率 |
| 典型误差 | 界面与流动近平行时压缩不足或阶梯化 | 法向误差、漂浮碎片、薄膜在欠分辨处断裂 |
| 实现代价 | 低 | 高 |

PLIC 通常比代数方法更锐利，在高曲率和较大时间步下更有利于保持相体积，但三维任意多面体上的几何求交、体积计算和并行实现明显更复杂。本程序采用代数的 CICSAM（第3.8.5节），没有实现 PLIC。

### 3.8.7 VOF 求解流程与检查

一个典型的 VOF 时间步为：

1. 由当前 $C_k$ 重构界面并计算体积分数界面通量；
2. 求解体积分数方程，检查 $\sum_kC_k=1$ 和 $0\leq C_k\leq1$；
3. 更新混合物密度、黏度及其他物性；
4. 计算界面法向、曲率和表面张力；
5. 用 SIMPLE、PIMPLE 或其他压力基方法求解混合物速度和压力；
6. 求解能量及其他耦合方程；
7. 检查总体积、总质量、界面位置和目标物理量，随后推进时间步。

对越界值进行简单裁剪只能作为很小数值误差的处理手段，不能代替有界通量格式，也不能用来掩盖显著的非守恒。溃坝等验证算例应同时比较自由面形状、测点压力、总液体体积和时间步敏感性。

### 3.8.8 混合物物性、平衡力与表面张力的程序实现

第3.8.4—3.8.7节给出了一般性的方法描述，其中体积分数的 CICSAM 面值构造与显式子步推进已在第3.8.5节结合程序实现一并说明。本节说明 `src/flow/multiphase/VofModel` 与 `SimpleSolver` 中与动量方程耦合的部分，这些细节决定了静止界面上能否得到“压力—重力—表面张力”的离散平衡。

#### 1. 混合物物性与动量方程

密度和黏度按体积分数线性混合：$\rho=\sum_kC_k\rho_k$，$\mu=\sum_kC_k\mu_k$。动量方程使用同一套混合物物性，$\rho$ 在面上用线性插值，质量通量 $\dot m_f=\rho_fQ_f$。注意界面处 $\rho$ 与 $\mu$ 的跨度可达 $10^{3}$ 量级，所以动量对角系数在界面两侧相差悬殊，Rhie–Chow 的 $D_f$ 必须按相邻单元的 $V/a_P$ 加权而不能取算术平均的 $a_P$。

#### 2. 平衡力：重力与压力

存在重力的多相流中，静水状态 $\nabla p=\rho\mathbf g$ 必须在离散意义上成立，否则界面附近会产生虚假的“伪流动”。程序把压力梯度力和重力合并成一个面法向量：

$$
f_f=\frac{-(p_N-p_P)+\rho_f\,\mathbf g\cdot\mathbf d_{PN}}{\delta_f},\qquad
\mathbf F_P=\frac1{V_P}\sum_f(\mathbf x_f-\mathbf x_P)\,f_f\,A_f\ (\text{含固定压力边界面}),
$$

其中 $\mathbf F_P$ 是由 Green 恒等式重构的单元中心力，作为动量方程的源项 $\mathbf F_PV_P$ 代替“$-\nabla p+\rho\mathbf g$”。Rhie–Chow 界面速度中的压力项相应改为

$$
\mathbf U_f\cdot\mathbf n_f\ \mathrel{+}=\ D_f\Big[\Big(f_f-\frac{\overline{\mathbf F}_f\cdot\mathbf d_{PN}}{\delta_f}\Big)\frac{\delta_f^2}{|\mathbf d_{PN}|^2}+b_f\Big],
$$

$b_f$ 为下一小节的表面张力面跳量。当 $p$ 恰好满足离散静水平衡（$f_f=\overline{\mathbf F}_f\cdot\mathbf d/\delta_f$ 对所有面成立）时，括号为零，界面速度无扰动；这就是溃坝初始时刻空气—水界面处不产生寄生速度的原因。

#### 3. 连续表面张力与表面张力的平衡力形式

表面张力 $\mathbf F_\sigma=\sigma\kappa\nabla C$ 的计算步骤为：

1. 体积分数以面积权重做 $N_s=$ `vof_smoothing_passes`（缺省 2）次平滑，$C_P^{\rm s}\leftarrow\sum_fA_fC_f/\sum_fA_f$；
2. 单位法向 $\mathbf n=\nabla C^{\rm s}/|\nabla C^{\rm s}|$（$|\nabla C^{\rm s}|<10^{-12}$ 处取 0），曲率 $\kappa_P=-\dfrac{1}{V_P}\sum_f\overline{\mathbf n}_f\cdot\mathbf A_f$；
3. 面曲率取梯度模加权平均 $\kappa_f=\dfrac{|\nabla C^{\rm s}_P|\kappa_P+|\nabla C^{\rm s}_N|\kappa_N}{|\nabla C^{\rm s}_P|+|\nabla C^{\rm s}_N|}$，面法向力为
$$
F_{\sigma,f}=\sigma\kappa_f\,\frac{C_N-C_P}{\delta_f}\quad(\text{使用未平滑的 }C),
$$
4. 单元中心力用与压力力相同的 Green 恒等式重构：$\mathbf F_{\sigma,P}=\dfrac{1}{V_P}\sum_f(\mathbf x_f-\mathbf x_P)F_{\sigma,f}A_f$，作为动量源；
5. 界面速度的 Rhie–Chow 跳量使用**同一个** $F_{\sigma,f}$：
$$
b_f=F_{\sigma,f}-\frac{\overline{\mathbf F}_{\sigma,f}\cdot\mathbf d_{PN}}{\delta_f}.
$$

第 5 步是平衡力条件（Francois 等，2006）的核心：面上的表面张力与面上的压力梯度采用同一模板，静止液滴内部压力才能把表面张力精确抵消。面力只在第 3 步计算并保存一次，第 5 步直接读取该值，而不是用另一种权重重新计算曲率，因此平衡条件在离散意义上严格成立。现已统一为仅在第 3 步计算一次面力并保存，第 5 步直接读取。该修改在静止液滴算例（$40\times40$）上对结果无可见影响（压差与寄生流速不变），因为界面充分光滑时两种权重几乎重合，但它使平衡条件在离散意义上严格成立。

#### 4. 本实现的限制

- 曲率由平滑后的体积分数梯度计算，精度为一阶；在界面分辨率低于约 $10$ 个单元每曲率半径时，寄生流会显著增强。静止液滴算例得到 $\Delta p$ 误差 $0.05\%$ 的同时，寄生速度仍为 $8.75\times10^{-3}\ \mathrm{m/s}$，量级上相当于 $0.9\%\ \sigma/\mu_l$。
- 体积分数输运方面的限制（一阶时间精度、没有 PLIC、子步代价）见第3.8.5节第6小节。

### 3.8.9 VOF 界面捕捉算例描述与结果分析

本项目在 `src/flow/multiphase/VofModel.hpp` 中实现了第3.8.5节的 CICSAM 压缩有界对流格式（按式 5.104—5.106 混合 HYPER-C 与 UQ，并辅以局部时间子步控制 $Co_{\mathrm{VOF}}$ 保证 $0\le C\le 1$ 及体积守恒），同时实现了 Francois 等人（2006）的**平衡力连续表面张力（Balanced-Force CSF）**——将面心表面张力 $\sigma\kappa_f(C_N-C_O)/\delta_f$ 与变密度重力项 $-\Delta p+\rho_f\mathbf g\cdot\mathbf d_{PN}$ 采用同一套面—体一致 Green 恒等式重构，并与 Rhie–Chow 界面跳变和静水压边界条件（`fixedFluxPressure`）严格配对。自动化验证 `make validate-multiphase` 中的两组 VOF 基准算例如下：

1. **二维静止圆形液滴 Young–Laplace 压差与寄生流检验（`vof_static_droplet`）**
   - **算例描述**：无重力单位正方形密闭域 $\Omega=[0,1]\times[0,1]\ \mathrm{m}^2$（$40\times40$ 均匀四边形网格，四壁无滑移），中心 $(0.5,0.5)$ 处初始化半径 $R=0.25\ \mathrm{m}$ 的圆形液滴（$C=1$）；液相 $\rho_l=100\ \mathrm{kg/m^3}$、$\mu_l=1.0\ \mathrm{Pa\cdot s}$，气相 $\rho_g=10\ \mathrm{kg/m^3}$、$\mu_g=0.5\ \mathrm{Pa\cdot s}$，表面张力系数 $\sigma=1.0\ \mathrm{N/m}$，对体积分数作 3 次平滑后求取界面法向与曲率。二维平衡态下液滴内外精确压差由 Young–Laplace 公式给出：$\Delta P_{\mathrm{exact}}=\sigma/R=1.0/0.25=4.0\ \mathrm{Pa}$，理论流速处处为零。
   - **结果与分析**：如图5.11所示，求解器测得液滴内外平均压差 $\Delta P=3.9980\ \mathrm{Pa}$，相对解析值误差仅 **$0.049\%$**；最大数值寄生流速被抑制在 $u_{\mathrm{parasitic}}=8.72\times10^{-3}\ \mathrm{m/s}$，液滴体积守恒偏差 $8.99\times10^{-5}$。这直接验证了平衡力 CSF 格式的关键机制：只有当表面张力通量与压力梯度在面心处采用完全相同的离散差分模板时，二者才能在离散意义下精确平衡，从而避免非平衡体心插值引发剧烈的界面伪涡流。

![VOF 静止液滴 Young-Laplace 压差与平衡力 CSF 寄生流验证](../validation/figures/multiphase_vof_droplet.svg)

**图5.11** VOF + Balanced-Force CSF 静止液滴验证：跨界面压力跳跃与 Young–Laplace 理论值 $\Delta P=\sigma/R=4.0\ \mathrm{Pa}$ 误差仅 $0.049\%$。

2. **二维重力溃坝自由表面演进（`vof_dambreak_2d`）**
   - **算例描述**：矩形槽道 $\Omega=[0,0.4]\times[0,0.25]\ \mathrm{m}^2$，左下角初始化宽 $a=0.1\ \mathrm{m}$、高 $0.2\ \mathrm{m}$ 的静水柱，采用**真实物性**：水 $\rho_w=1000\ \mathrm{kg/m^3}$、$\mu_w=1.0\times10^{-3}\ \mathrm{Pa\cdot s}$，空气 $\rho_a=1.2\ \mathrm{kg/m^3}$、$\mu_a=1.8\times10^{-5}\ \mathrm{Pa\cdot s}$（密度比 $833$），重力 $g=-9.81\ \mathrm{m/s^2}$、$\sigma=0$。左、右、底壁面为**无滑移**，顶部为大气定压出口（$p=0,\ C=0$）。采用 CICSAM（$k_\gamma=1.0$、子步上限 $Co_{\mathrm{VOF}}=0.2$）与后向 Euler 推进至 $t=0.20\ \mathrm{s}$。基准网格为 $96\times60$（$\Delta x=\Delta y=4.17\ \mathrm{mm}$，$\Delta t=1.25\ \mathrm{ms}$），并与 $48\times30$（$\Delta t=2.5\ \mathrm{ms}$）网格做对比；每个时间步最多 600 次 SIMPLE 外迭代、收敛容差 $10^{-4}$。
   - **结果与分析**：如图5.12所示，水柱在重力驱动下坍塌并沿底壁向右推进。$t=0.20\ \mathrm{s}$（无量纲时间 $T=t\sqrt{g/a}=1.98$）时水舌前锋位置在 $96\times60$ 网格上为 $x_{\mathrm{toe}}/a=3.772$，在 $48\times30$ 网格上为 $3.753$，两者相差 $0.51\%$，说明前锋位置对网格已基本收敛；$t=0.15\ \mathrm{s}$ 时 $x_{\mathrm{toe}}/a$ 分别为 $2.769$ 与 $2.792$，相差 $0.8\%$。将网格再加密到 $192\times120$（$\Delta t=0.625\ \mathrm{ms}$）的独立计算在 $t=0.1606\ \mathrm{s}$ 处因单个时间步 600 次外迭代内未达到容差而终止，在此之前 $t=0.15\ \mathrm{s}$ 的 $x_{\mathrm{toe}}/a=2.774$，介于 $48\times30$ 的 $2.769$ 与 $96\times60$ 的 $2.792$ 之间，同样支持网格收敛的结论；该超细网格计算没有走完全程，因此验证准则中不包含它。本项目**没有**把结果与 Martin–Moyce（1952）的实验表值做定量比较：作者无法核实该表的数值，也不能确定其无量纲化与本算例的槽道宽度一致，所以只检验前锋位置的物理合理范围（$2.5<x_{\mathrm{toe}}/a<4.5$）和网格收敛性（相对差 $<3\%$）。在整个剧烈变形过程中，自由表面保持锐利（仅跨越 $1\text{–}2$ 层网格），体积分数严格有界于 $C\in[0.000,1.000]$，全局液相体积守恒相对误差为 **$2.43\times10^{-15}$**（机器精度）。

![VOF CICSAM 二维溃坝自由表面形态演进](../validation/figures/multiphase_vof_dambreak.svg)

**图5.12** VOF CICSAM 二维溃坝自由表面演进与底壁静水压力分布：界面保持锐利有界（$C\in[0,1]$），全过程相体积守恒误差低至 $2.43\times10^{-15}$。

## 3.9 代数滑移与 Euler–Euler 多流体模型

### 3.9.1 VOF 的局限与其他模型

VOF 需要网格解析界面，三维瞬态计算成本较高，不适合大量亚网格气泡、液滴或颗粒。对于高度分散体系，可以采用：

- **代数滑移模型（ASM）**：求解混合物方程和各相体积分数，用代数关系估计相间滑移；
- **Euler–Euler 多流体模型**：分别求解各相连续性、动量和能量方程，通过相间交换项耦合；
- **Euler–Lagrange 模型**：连续相在欧拉网格上求解，离散相逐个或按颗粒包追踪。

### 3.9.2 代数滑移模型

定义混合密度、质量平均速度和漂移速度：

$$
\rho_m=\sum_kC_k\rho_k,
\qquad
\mathbf U_m=\frac{\sum_kC_k\rho_k\mathbf U_k}{\rho_m},
\qquad
\mathbf U_{dr,k}=\mathbf U_k-\mathbf U_m.
\tag{5.108}
$$

混合物连续性和动量方程为

$$
\frac{\partial\rho_m}{\partial t}
+\nabla\cdot(\rho_m\mathbf U_m)=0,
\tag{5.109}
$$

$$
\begin{aligned}
\frac{\partial\rho_m\mathbf U_m}{\partial t}
+\nabla\cdot(\rho_m\mathbf U_m\otimes\mathbf U_m)
={}&-\nabla p+\nabla\cdot\boldsymbol\tau_m+\rho_m\mathbf g\\
&-\nabla\cdot\left(\sum_kC_k\rho_k
\mathbf U_{dr,k}\otimes\mathbf U_{dr,k}\right).
\end{aligned}
\tag{5.110}
$$

次相 $p$ 的体积分数方程可写为

$$
\frac{\partial C_p\rho_p}{\partial t}
+\nabla\cdot(C_p\rho_p\mathbf U_m)
=-\nabla\cdot(C_p\rho_p\mathbf U_{dr,p})
+\sum_q(\dot m_{qp}-\dot m_{pq}),
\tag{5.111}
$$

其中 $\dot m_{qp}$ 表示由 $q$ 相转入 $p$ 相的质量率。ASM 适合各相运动方向基本一致、滑移较小的流动，并通过经验关系避免为每一相单独求解完整动量方程。

### 3.9.3 滑移速度与漂移通量

定义次相 $p$ 相对主相 $q$ 的滑移速度

$$
\mathbf U_{pq}=\mathbf U_p-\mathbf U_q.
\tag{5.112}
$$

漂移速度与滑移速度的关系为

$$
\mathbf U_{dr,p}=\mathbf U_{pq}
-\sum_k\frac{C_k\rho_k}{\rho_m}\mathbf U_{kq}.
\tag{5.113}
$$

一种局部平衡漂移通量模型给出

$$
\mathbf U_{pq}
=\frac{\tau_p}{f_{drag}}\frac{\rho_p-\rho_m}{\rho_p}\mathbf a,
\qquad
\mathbf a=\mathbf g-\frac{\mathrm D\mathbf U_m}{\mathrm Dt},
\qquad
\tau_p=\frac{\rho_pd_p^2}{18\mu_q}.
\tag{5.114}
$$

Schiller–Naumann 阻力修正为

$$
f_{drag}=\frac{C_DRe_p}{24}
=\begin{cases}
1+0.15Re_p^{0.687}, & Re_p\lesssim1000,\\
0.0183Re_p, & Re_p\gtrsim1000.
\end{cases}
\tag{5.115}
$$

其中相对雷诺数按颗粒直径、滑移速度和主相物性计算。湍流条件下还需考虑离散相的湍流扩散。漂移通量模型形式简单，但其准确性高度依赖局部平衡和滑移关系是否成立。

### 3.9.4 Euler–Euler 两流体方程

Euler–Euler 模型为每一相分别建立守恒方程，并假设各相共享压力。以 $q$ 相为例：

$$
\frac{\partial C_q\rho_q}{\partial t}
+\nabla\cdot(C_q\rho_q\mathbf U_q)
=\dot m_{pq}-\dot m_{qp}+S_q,
\tag{5.116}
$$

$$
\begin{aligned}
&\frac{\partial C_q\rho_q\mathbf U_q}{\partial t}
+\nabla\cdot(C_q\rho_q\mathbf U_q\otimes\mathbf U_q)\\
&\quad=-C_q\nabla p+\nabla\cdot\boldsymbol\tau_q
+C_q\rho_q\mathbf g+\mathbf R_{pq}
+\dot m_{pq}\mathbf U_{pq}^{\mathrm{int}}-\dot m_{qp}\mathbf U_{qp}^{\mathrm{int}}
+\mathbf F_{\mathrm{lift},q}+\mathbf F_{\mathrm{vm},q}+\mathbf F_q .
\end{aligned}
\tag{5.117}
$$

各相体积分数满足

$$
C_p+C_q=1.
\tag{5.118}
$$

式（5.117）中的 $\mathbf U_{pq}^{\mathrm{int}}$ 表示传质界面速度（与第3.9.2节的滑移速度 $\mathbf U_{pq}=\mathbf U_p-\mathbf U_q$ 区分），通常取供体相速度：例如 $p$ 相向 $q$ 相传质时，进入 $q$ 相的动量按 $\mathbf U_{pq}^{\mathrm{int}}=\mathbf U_p$ 计算。相间作用力满足作用—反作用关系

$$
\mathbf R_{pq}=-\mathbf R_{qp},
\qquad
\mathbf F_{*,p}=-\mathbf F_{*,q}.
\tag{5.119}
$$

### 3.9.5 相间阻力、升力与虚拟质量力

相间阻力常写成

$$
\mathbf R_{pq}=K_{pq}(\mathbf U_p-\mathbf U_q),
\qquad
K_{pq}=K_{qp}
=\frac{C_pC_q\rho_pf_{drag}}{\tau_p},
\tag{5.120}
$$

$$
Re_p=\frac{\rho_q|\mathbf U_p-\mathbf U_q|d_p}{\mu_q}.
\tag{5.121}
$$

作用于分散相（颗粒或气泡）$p$ 上的 Auton–Drew–Lahey 升力可写为

$$
\mathbf F_{\mathrm{lift},p}
=C_L C_p\rho_q(\mathbf U_q-\mathbf U_p)
\times(\nabla\times\mathbf U_q),
\qquad
\mathbf F_{\mathrm{lift},q}=-\mathbf F_{\mathrm{lift},p},
\tag{5.122}
$$

其中正升力系数（如无黏球体极限 $C_L=0.5$）在上升剪切管流中推动气泡朝低速近壁区迁移；变形大气泡在尾涡不对称影响下可能出现负升力系数并向管道中心聚集。

其中 $C_L$ 依模型和流动条件确定。升力与主相速度梯度及滑移有关，对很小或紧密堆积颗粒不宜直接套用稀相关系。

虚拟质量力表示次相相对主相加速时带动周围流体所产生的惯性效应：

$$
\mathbf F_{vm,p}
=C_{VM}C_p\rho_q
\left(\frac{\mathrm D_q\mathbf U_q}{\mathrm Dt}
-\frac{\mathrm D_p\mathbf U_p}{\mathrm Dt}\right),
\tag{5.123}
$$

其中 $C_{VM}$ 常取约0.5，$\mathrm D_q/\mathrm Dt=\partial/\partial t+\mathbf U_q\cdot\nabla$。当次相密度远小于主相密度时，虚拟质量效应尤其重要。上述封闭项通常非线性，并依赖粒径和流型，是多流体模型收敛较慢和不确定性的主要来源。

### 3.9.6 多相模型的选择

| 模型 | 典型前提 | 主要输出 | 典型问题 |
|---|---|---|---|
| VOF | 界面可由网格解析，各相共享速度 | 界面位置和形状 | 自由表面、分层流、微通道液滴 |
| ASM | 分散较均匀，滑移较小且可代数估计 | 混合物场、体积分数和漂移速度 | 液固悬浮、低到中等浓度鼓泡 |
| Euler–Euler | 各相可具有不同速度，需描述相间作用 | 各相体积分数、速度和温度 | 鼓泡塔、流化床、沉降 |
| Euler–Lagrange | 离散相较稀疏，颗粒间作用可忽略或另建模 | 颗粒轨迹及相间源项 | 喷雾、粉尘、蒸发液滴 |

工程经验上可按分散相体积分数作初步划分：Euler–Lagrange 常用于低于约 10% 的稀疏离散相，ASM 适用于一定范围内的中等浓度分散体系，Euler–Euler 可处理更高浓度和更复杂的相间运动。这些数值不是普适判据，粒径、Stokes 数、碰撞和聚并破碎同样重要。

### 3.9.7 代数滑移模型（ASM）的程序实现

ASM 只求解一套混合物动量方程和一个分散相体积分数方程；相对运动由局域平衡的代数关系给出。实现位于 `AlgebraicSlipModel`，每个外迭代依次完成如下步骤。

**1. 滑移速度（Manninen 关系 + Schiller–Naumann 阻力）。**设连续相为 $q$、分散相为 $p$，混合物密度 $\rho_m=\alpha_p\rho_p+\alpha_q\rho_q$，则相对速度

$$
\mathbf U_s=\mathbf U_p-\mathbf U_q=\frac{d_p^2(\rho_p-\rho_m)}{18\mu_q\,f_D}\,\mathbf g\;h(\alpha_p),\qquad
f_D=\begin{cases}1+0.15\,Re_p^{0.687},&Re_p<1000\\ 0.44\,Re_p/24,&Re_p\ge1000\end{cases},
\quad Re_p=\frac{\rho_q|\mathbf U_s|d_p}{\mu_q}.
$$

$f_D$ 依赖于待求的 $|\mathbf U_s|$，用固定点迭代求解：从 Stokes 解（$f_D=1$）出发迭代 8 次。这里只保留重力—曳力平衡，不包含局部加速度项，因此称“局域平衡”；对 Stokes 数较大的颗粒该近似不再成立。

阻碍沉降函数 $h(\alpha_p)$：在密堆积极限 $\alpha_{\max}<1$（`max_packing`，缺省 $0.63$）时，缺省取线性形式 $h=1-\alpha_p/\alpha_{\max}$，若给定 `hindered_exponent` $n>0$ 则取 $h=(1-\alpha_p/\alpha_{\max})^n$；$\alpha_{\max}\ge1$ 且 $n>0$ 时取 Richardson–Zaki 形式 $h=(1-\alpha_p)^n$。浓度达到堆积极限时 $h\to0$，滑移自然停止。

**2. 漂移速度与漂移应力。**由质量分数 $c_p=\alpha_p\rho_p/\rho_m$ 得各相相对于混合物质心速度的漂移速度

$$
\mathbf U_{dp}=(1-c_p)\,\mathbf U_s,\qquad \mathbf U_{dq}=-c_p\,\mathbf U_s,
$$

它们满足 $\alpha_p\rho_p\mathbf U_{dp}+\alpha_q\rho_q\mathbf U_{dq}=0$。混合物动量方程增加漂移应力散度

$$
\mathbf S_{\rm drift}=-\nabla\!\cdot\!\big(\alpha_p\rho_p\mathbf U_{dp}\mathbf U_{dp}+\alpha_q\rho_q\mathbf U_{dq}\mathbf U_{dq}\big),
$$

离散为面通量 $\sum_f\big[\alpha_{p,f}\rho_p\mathbf U_{dp,f}(\mathbf U_{dp,f}\cdot\mathbf A_f)+\alpha_{q,f}\rho_q\mathbf U_{dq,f}(\mathbf U_{dq,f}\cdot\mathbf A_f)\big]/V_P$（面值线性插值），作为显式源项。

**3. 分散相体积分数的输运。**

$$
\frac{\partial\alpha_p}{\partial t}+\nabla\!\cdot\!\big[\alpha_p(\mathbf U_m+\mathbf U_{dp})\big]=\nabla\!\cdot\!(D_s\nabla\alpha_p),
$$

$D_s=$ `slip_diffusivity`（缺省 0，可用于抑制数值振荡）。面上的分散相体积通量 $Q^{d}_f=Q^m_f+\mathbf U_{dp,f}\cdot\mathbf A_f$，其中 $Q^m_f$ 为混合物体积通量，不可穿透壁面（$Q^m_f=0$ 且非 Dirichlet 边界）强制 $Q^d_f=0$。体积分数方程与 VOF 一样采用外迭代内从 $\alpha^n$ 出发的**一阶迎风显式子步**，子步数由

$$
N_{\rm sub}=\Big\lceil\frac{\Delta t\max_P\big(\sum Q^d_{\rm out}/V_P+4D_s/V_P\big)}{\max(Co_{\rm ASM},0.05)}\Big\rceil,\qquad Co_{\rm ASM}=\texttt{asm\_max\_courant}=0.25
$$

确定。**堆积限制器**：若受体单元已达 $\alpha\ge\alpha_{\max}$ 且面上没有混合物对流通量（即颗粒仅靠漂移运动），则关闭该面的漂移通量；每个子步结束后将 $\alpha_p$ 限制在 $[0,\alpha_{\max}]$。这使底部堆积床层的浓度停留在 $\alpha_{\max}$ 以下而不是无限增长。

**4. 一致性。**每个外迭代结束后重新由新的 $\alpha_p$ 更新 $\rho_m$、$\mu_m$ 并重算滑移与漂移，使混合物动量方程所用的物性、漂移应力和下一次迭代的体积分数通量保持同步。对一维 Kynch 批量沉降，恒浓区的稳态滑移速度 $|\mathbf U_s|=d_p^2(\rho_p-\rho_m)g\,h/(18\mu_qf_D)$ 是解析解，程序在 $10^{-7}$ 相对误差内复现（见第3.9.9节）；清液界面推进速度由 $\alpha_p$ 的特征线速度决定，受一阶迎风数值扩散和床层压缩影响，需要用网格加密而非单点误差判断。

### 3.9.8 Euler–Euler 双流体模型的程序实现

本项目实现的是**约化双流体**形式：混合物质量守恒与混合物动量方程仍由 SIMPLE 求解（保证压力—速度耦合与整体守恒），两相各自的速度由两相动量方程的局部代数部分消元得到，分散相体积分数用分散相速度输运。每个外迭代的处理如下。

**1. 两相动量方程的单元级装配。**对相 $k=0$（连续相）与 $k=1$（分散相），每个单元装配

$$
\Big(\alpha_k\rho_k\frac{V}{\Delta t}+\sum a_{k,nb}\Big)\mathbf u_k=\sum a_{k,nb}\mathbf u_{k,nb}+\alpha_k\rho_k\frac{V}{\Delta t}\mathbf u_k^n+\alpha_kV(\rho_k\mathbf g-\nabla p)+\mathbf M_k,
$$

邻点系数由两部分组成：（1）相黏性扩散 $\alpha_{k,f}\mu_kA_f/\delta_f$；（2）**减去相连续性后的非守恒迎风对流**——只把 $|\dot m_{k,f}|$ 同时加到受体单元的对角与右端，使矩阵在 $\alpha_k\to0$ 时仍是对角占优的 M 矩阵，避免 $\alpha_k\to0$ 时守恒型对流项造成的负系数和奇异性。体积分数下限取 $10^{-6}$。

**2. 部分消元算法（PEA）。**相间阻力

$$
\mathbf M_1=-\mathbf M_0=K(\mathbf u_0-\mathbf u_1),\qquad K=\frac{18\mu_0\,\alpha_1f_D}{d_p^2}V\ (\text{单元内}),
$$

$f_D$ 为 Schiller–Naumann 因子（同 ASM）。令 $d_k$ 为第 $k$ 相对角系数，$r_k$ 为右端项，则单元内 $2\times2$ 系统

$$
(d_0+K)\mathbf u_0-K\mathbf u_1=\mathbf r_0,\qquad -K\mathbf u_0+(d_1+K)\mathbf u_1=\mathbf r_1
$$

只需要滑移速度 $\mathbf u_1-\mathbf u_0$ 就够了。消去后得到**无相消的**表达式

$$
\mathbf u_1-\mathbf u_0=\frac{d_0\mathbf r_1-d_1\mathbf r_0}{d_0d_1+K(d_0+d_1)},
$$

分母恒正，当 $K\to\infty$（强耦合）时 $\mathbf u_1-\mathbf u_0\to0$，$K\to0$ 时退化为两相独立求解，任意 $K$ 下都不会出现 $K$ 很大时直接解 $2\times2$ 系统的病态。为保证与混合物速度一致，由 SIMPLE 得到的质量平均混合物速度 $\mathbf U_m$ 重新分配：

$$
\mathbf u_0=\mathbf U_m-c_1\mathbf u_s,\qquad
\mathbf u_1=\mathbf U_m+(1-c_1)\mathbf u_s,\qquad c_1=\frac{\alpha_1\rho_1}{\alpha_0\rho_0+\alpha_1\rho_1},
$$

其中 $\mathbf u_s=\mathbf u_1-\mathbf u_0$。这样 $\alpha_0\rho_0\mathbf u_0+\alpha_1\rho_1\mathbf u_1=\rho_m\mathbf U_m$ 严格成立。上述装配—消元—重分配循环做 $4$ 次（扫掠），每次对相速度做亚松弛 $\mathbf u_k\leftarrow(1-\omega)\mathbf u_k+\omega\mathbf u_k^{\rm new}$（`phase_relaxation` $=\omega=0.7$），使邻点速度项在扫掠间逐步更新。

**3. 分散相体积分数。**

$$
\frac{\partial\alpha_1}{\partial t}+\nabla\!\cdot\!(\alpha_1\mathbf u_1)=0,
$$

采用与 ASM 相同的一阶迎风显式子步，面通量由分散相速度的线性插值构造（不可穿透壁面取 0），子步数 $N_{\rm sub}=\lceil Co_{\max}/Co_{\rm EE}\rceil$（`euler_max_courant`，缺省 0.25，上限 200），并施加相同的堆积限制 $\alpha_1\le\alpha_{\max}$。

**4. 返回混合物方程的漂移应力。**设 $\mathbf u_{dk}=\mathbf u_k-\mathbf U_m$，混合物动量方程中的源项

$$
\mathbf S_{\rm drift}=-\nabla\!\cdot\!\big(\alpha_0\rho_0\mathbf u_{d0}\mathbf u_{d0}+\alpha_1\rho_1\mathbf u_{d1}\mathbf u_{d1}\big),
$$

与 ASM 的形式相同，区别是 $\mathbf u_{dk}$ 来自两相动量方程而非代数关系。

**5. 适用范围与代价。**该约化形式不引入虚拟质量力、升力和湍流分散，只含 Schiller–Naumann 曳力；相间压力共享同一个压力场 $p$（所有相共压）。它比完整的双流体耦合压力求解便宜，但相间的压力—体积分数耦合（如浓度大梯度下的“固相压力”）只通过堆积限制器间接体现。Kynch 沉降算例中它给出的恒浓区相对速度由力平衡（$\rho_p-\rho_q$）决定，与 ASM 的 $(\rho_p-\rho_m)$ 浮力因子不同，所以两个模型的稳态相对速度并不相同（$0.01711$ 对 $0.01585\ \mathrm{m/s}$），这是模型的差异而不是数值误差。

### 3.9.9 ASM 与 Euler–Euler 批量沉降算例描述与结果分析

本项目在 `src/flow/multiphase/AlgebraicSlipModel.hpp` 与 `EulerEulerModel.hpp` 中分别实现了代数滑移混合物模型与 Euler–Euler 双流体模型：前者基于 Manninen 局域平衡滑移关系（式 5.114）、Schiller–Naumann 阻力关联（式 5.115）与漂移应力散度（式 5.110）耦合混合物动量方程；后者对两相动量方程采用**无相消误差的精确代数部分消元算法（PEA）**（对角耦合行列式 $\Delta=d_0d_1+K_{01}(d_0+d_1)>0$，在任意强曳力下无条件稳定），并以相连续性减除后的非守恒迎风对流确保分散相体积分数 $C_p\to 0$ 时离散矩阵严格维持 M-矩阵对角占优与有界性。

**验证算例：一维 Kynch 液固批量沉降柱（`asm_settling_column` 与 `euler_euler_settling`）**

- **算例描述**：竖直沉降柱 $\Omega=[0,0.1]\times[0,1.0]\ \mathrm{m}^2$（$4\times40$ 均匀网格），连续液相 $\rho_q=1000\ \mathrm{kg/m^3}$、$\mu_q=0.01\ \mathrm{Pa\cdot s}$，分散固相颗粒 $\rho_p=2500\ \mathrm{kg/m^3}$、$\mu_p=0.05\ \mathrm{Pa\cdot s}$、粒径 $d_p=5.0\times10^{-4}\ \mathrm{m}$，密堆积极限 $C_{\max}=0.63$。初始时刻 $y\in[0,0.8]\ \mathrm{m}$ 区域充满均匀悬浮液（$C_p=0.05$），上部 $y\in(0.8,1.0]\ \mathrm{m}$ 为清液（$C_p=0$），流体与颗粒均静止；底部无滑移，两侧滑移，顶部定静压 $p=0$。重力 $g=-9.81\ \mathrm{m/s^2}$，采用后向 Euler 推进（$\Delta t=0.2\ \mathrm{s}$ 至 $t=8.0\ \mathrm{s}$）。由 Kynch 批量沉降理论，恒浓区内部将迅速达到重力—浮力—曳力平衡的终端相对沉降速度，上方清液界面以稳态速率向下移动，底部则因固相堆积形成高浓度压缩床层。
- **结果与分析**：定量对比列于下表，浓度分布与相对速度演进见图5.13。

| 沉降算例与模型 | 稳态相对/滑移速度（数值 vs. 解析） | 速度相对误差 | $t=8\ \mathrm{s}$ 清液锋面 $y_{\mathrm{front}}$（理论参考） | 底部浓缩床层 $C_p$ | 固相总体积守恒误差 |
|---|---|---:|---|---:|---:|
| `asm_settling_column`（ASM） | $0.015849\ \mathrm{m/s}$ vs. $0.015849\ \mathrm{m/s}$ | $2.35\times10^{-7}$（$0.000\%$） | $0.690\ \mathrm{m}$（参考 $0.673\ \mathrm{m}$） | $0.251$ | $9.76\times10^{-15}$ |
| `euler_euler_settling`（Euler–Euler） | $0.017110\ \mathrm{m/s}$ vs. $0.017110\ \mathrm{m/s}$ | $4.20\times10^{-6}$（$0.0004\%$） | $0.681\ \mathrm{m}$（参考 $0.663\ \mathrm{m}$） | $0.277$ | $1.32\times10^{-14}$ |

两个模型均清晰分辨出经典 Kynch 沉降三区结构（顶部清液区、中部 $C_p=0.05$ 恒浓沉降区与底部浓缩堆积床层），且固相总体积均守恒至 $10^{-15}\text{–}10^{-14}$ 机器精度。更有物理启发意义的是两模型稳态速度的细微差异：在相同工况下，Euler–Euler 双流体模型分别求解固相下沉速度与被排挤液相的逆向上升速度，相间曳力平衡浮力差 $(\rho_p-\rho_q)g$，对应平衡相对速度 $0.017110\ \mathrm{m/s}$；而 ASM 采用质量平均混合物密度 $\rho_m$ 构造浮力因子 $(\rho_p-\rho_m)/\rho_p$（式 5.114），得到 $0.015849\ \mathrm{m/s}$。两者的数值求解均以 $10^{-7}\text{–}10^{-6}$ 量级精确还原各自数学模型的解析终端速度，且 PEA 耦合与静水平衡重力保证了沉降柱内无非物理压力振荡。

![ASM 与 Euler-Euler 模型 Kynch 批量沉降锋面与底床浓缩对比](../validation/figures/multiphase_asm_euler_settling.svg)

**图5.13** 代数滑移模型（ASM）与双流体模型（Euler–Euler PEA）在 Kynch 批量沉降柱中的浓度剖面与相对速度对比：清液区、恒浓沉降区与底部压缩床层清晰分辨，终端相对速度与解析值吻合至 $10^{-6}$ 量级。

## 3.10 Euler–Lagrange 颗粒追踪

### 3.10.1 颗粒运动方程

Euler–Lagrange 方法适合固体颗粒、液滴或气泡分散在连续流体中的问题，可计算轨迹以及相间质量、动量和热量交换。单个球形颗粒满足

$$
\frac{\mathrm d\mathbf X_p}{\mathrm dt}=\mathbf V_p,
\tag{5.124}
$$

$$
m_p\frac{\mathrm d\mathbf V_p}{\mathrm dt}
=\frac12C_D\rho_g|\mathbf V_g-\mathbf V_p|
(\mathbf V_g-\mathbf V_p)A_p
+V_p(\rho_p-\rho_g)\mathbf g+m_p\mathbf F_{add},
\tag{5.125}
$$

其中

$$
m_p=\rho_pV_p=\rho_p\frac{\pi d_p^3}{6},
\qquad
A_p=\frac{\pi d_p^2}{4}.
\tag{5.126}
$$

将阻力项写成粒子弛豫形式，可得

$$
\frac{\mathrm d\mathbf V_p}{\mathrm dt}
=F_D(\mathbf V_g-\mathbf V_p)
+\frac{\rho_p-\rho_g}{\rho_p}\mathbf g+\mathbf F_{add},
\qquad
F_D=\frac{3\mu_gC_DRe_p}{4\rho_pd_p^2},
\tag{5.127}
$$

$$
Re_p=\frac{\rho_gd_p|\mathbf V_p-\mathbf V_g|}{\mu_g},
\qquad
C_D=\begin{cases}
\dfrac{24}{Re_p}\left(1+\dfrac16Re_p^{2/3}\right), & Re_p\lesssim1000,\\[6pt]
0.424, & Re_p\gtrsim1000.
\end{cases}
\tag{5.128}
$$

附加力可包括升力、虚拟质量力、压力梯度力、Brown 力和热泳力等，应根据粒径和流动条件选取。

### 3.10.2 颗粒传热与传质

令 $\dot m_{evap}>0$ 为蒸发质量率，则颗粒质量满足

$$
\frac{\mathrm dm_p}{\mathrm dt}=-\dot m_{evap},
\qquad
\dot m_{evap}=h_mA_p\rho_\infty\ln(1+B_M),
\tag{5.129}
$$

其中 $B_M$ 为传质驱动势。若把蒸发潜热 $L$ 单独计入能量平衡，颗粒温度满足

$$
m_pc_p\frac{\mathrm dT_p}{\mathrm dt}
=h_qA_p(T_\infty-T_p)-\dot m_{evap}L.
\tag{5.130}
$$

传热传质系数常用 Frössling 或 Ranz–Marshall 关联：

$$
Sh=\frac{h_md_p}{\mathcal D}
=2.0+0.6Re_p^{1/2}Sc^{1/3},
\qquad
Nu=\frac{h_qd_p}{\lambda}
=2.0+0.6Re_p^{1/2}Pr^{1/3}.
\tag{5.131}
$$

蒸发时 $d_p$ 随质量损失减小，组分、温度和直径必须同步更新。若发生沸腾、表面燃烧或凝结，应替换为相应的质量和能量模型。

### 3.10.3 单向与双向耦合

**单向耦合**只考虑连续相对颗粒的阻力、热传导和湍流作用，颗粒不改变连续相，适合极稀薄且负载很小的体系。

**双向耦合**还将颗粒产生的质量、动量和能量源项反馈到连续相：

$$
\frac{\partial\rho}{\partial t}+\nabla\cdot(\rho\mathbf V_f)=S_\rho,
\tag{5.132}
$$

$$
\frac{\partial\rho y_k}{\partial t}
+\nabla\cdot(\rho\mathbf V_fy_k)
=-\nabla\cdot\mathbf j_k+S_{y_k},
\tag{5.133}
$$

$$
\frac{\partial\rho\mathbf V_f}{\partial t}
+\nabla\cdot(\rho\mathbf V_f\otimes\mathbf V_f)
=-\nabla p+\nabla\cdot\boldsymbol\tau+\rho\mathbf g+\mathbf S_V,
\tag{5.134}
$$

$$
\frac{\partial\rho h}{\partial t}+\nabla\cdot(\rho\mathbf V_fh)
=\nabla\cdot(\lambda\nabla T)+S_q.
\tag{5.135}
$$

在单元 $V_c$ 中，颗粒源项由该单元内所有颗粒或颗粒包累加并除以 $V_c$。例如，蒸发使气相质量增加，颗粒对气体的阻力与气体对颗粒的阻力大小相等、方向相反，颗粒与气体之间的换热量也应成对出现。若使用统计颗粒包，还必须乘以每个包代表的实际颗粒数，避免把颗粒包当成单个颗粒而低估耦合强度。

### 3.10.4 湍流分散与湍流调制

湍流对颗粒的影响包括两方面：

- **湍流分散效应**：瞬时速度脉动改变颗粒轨迹、沉积、聚并和破碎；
- **湍流调制效应**：颗粒反过来削弱或增强连续相湍流，需要在湍流方程中增加相应源项。

在 RANS 流场中，离散随机行走模型用随机速度近似湍流脉动：

$$
u'_i=\zeta_i\sqrt{\frac{2k}{3}}
\quad (i=1,2,3),
\qquad
\tau_e\approx0.3\frac{k}{\varepsilon},
\tag{5.136}
$$

其中 $\zeta_i$ 为各速度分量独立抽样的标准正态随机数（避免与式（5.135）中的导热系数 $\lambda$ 混淆）。颗粒在一个涡寿命内跟随当前脉动速度，寿命结束后重新抽样。LES 中则优先直接使用可解尺度瞬时速度，避免重复加入不适当的随机脉动。

### 3.10.5 颗粒追踪计算流程

稳态双向耦合通常采用以下外迭代：

1. 求解连续相流场、温度和组分；
2. 在连续相场上积分颗粒轨迹、直径和温度；
3. 计算各单元的质量、动量和能量交换源项；
4. 更新湍流分散或调制模型；
5. 将源项反馈连续相并重新求解；
6. 重复至连续相、颗粒轨迹和源项均收敛。

非稳态问题则需要在每个时间步内处理颗粒穿格、边界碰撞、蒸发和源项累加。颗粒时间步与流体时间步可以不同，但必须保证轨迹积分和交换量的时间一致性。

### 3.10.6 DPM 颗粒追踪的程序实现

`DpmModel` 把颗粒组织成**颗粒包（parcel）**：每个包代表 $N_{\rm p}$ 个相同的真实颗粒，保存位置 $\mathbf x_p$、速度 $\mathbf u_p$、直径 $d_p$、密度 $\rho_p$、单颗质量 $m_p$ 和所在单元编号。连续相场在每个流场时间步结束（外迭代的 SIMPLE 完成）后冻结，所有颗粒在其上积分一个流场时间步 $\Delta t$，再拆成 `dpm_substeps`（缺省 20）个子步 $\Delta t_s=\Delta t/N_s$。

**1. 局部流体速度。**颗粒所在单元的速度用最小二乘梯度做线性重构

$$
\mathbf u_f=\mathbf U_c+\nabla\mathbf U_c\cdot(\mathbf x_p-\mathbf x_c),
$$

物性取该单元的 $\rho_f$、$\mu_f$。

**2. 指数解析积分器。**颗粒方程（无升力、无虚拟质量、无 Basset 力）为

$$
\frac{\mathrm d\mathbf u_p}{\mathrm dt}=\frac{\mathbf u_f-\mathbf u_p}{\tau_p}+\mathbf g\,\frac{\rho_p-\rho_f}{\rho_p},\qquad
\tau_p=\frac{\rho_pd_p^2}{18\mu_f\,f_D},\quad f_D=\begin{cases}1+0.15Re_p^{0.687}&Re_p<1000\\0.44Re_p/24&Re_p\ge1000\end{cases},
$$

$Re_p=\rho_f|\mathbf u_f-\mathbf u_p|d_p/\mu_f$（`dpm_stokes_drag = true` 时取 $f_D=1$）。在一个子步内冻结 $\tau_p$ 和 $\mathbf u_f$，右端变为 $(\mathbf u_{\rm eq}-\mathbf u_p)/\tau_p$，其中 $\mathbf u_{\rm eq}=\mathbf u_f+\tau_p\mathbf g(\rho_p-\rho_f)/\rho_p$ 为终端速度对应的平衡速度，解析解为

$$
\mathbf u_p^{s+1}=\mathbf u_{\rm eq}+(\mathbf u_p^s-\mathbf u_{\rm eq})\,\mathrm e^{-\Delta t_s/\tau_p},\qquad
\mathbf x_p^{s+1}=\mathbf x_p^s+\mathbf u_{\rm eq}\Delta t_s+(\mathbf u_p^s-\mathbf u_{\rm eq})\,\tau_p\big(1-\mathrm e^{-\Delta t_s/\tau_p}\big).
$$

当 $\Delta t_s/\tau_p>50$ 时取 $\mathrm e^{-\Delta t_s/\tau_p}=0$。它在 $\tau_p\to0$（示踪颗粒）时无条件稳定并给出 $\mathbf u_p\to\mathbf u_{\rm eq}$，在 $\tau_p\to\infty$ 时给出匀速运动，因此子步数不受 Stokes 数限制；唯一的精度限制来自 $\tau_p$ 和 $\mathbf u_f$ 在子步内的冻结。Stokes 重力沉降算例（常 $f_D$、均匀场）中冻结误差为零，积分误差因此在机器精度（$2\times10^{-12}$）。

**3. 单元定位与壁面。**每个子步末用点在单元内的几何判定（从上一个单元及其邻居开始搜索）确定颗粒是否换了单元。若 $\mathbf x_p^{s+1}$ 不在任何单元内，颗粒穿过了边界：在当前单元的边界面中取距离最近者，按 `dpm_wall_mode` 处理：

- `reflect`：法向速度反号并乘恢复系数，$\mathbf u_p\leftarrow\mathbf u_p^{s+1}-\mathbf n\big[(1+e)\,\mathbf u_p^{s+1}\!\cdot\!\mathbf n\big]$，位置沿法向镜像回单元内（$e=$ `dpm_restitution`，缺省 0.9）；
- `trap`：颗粒速度清零并停止追踪；
- 其他：视为逃逸（出口），颗粒停止追踪并从计算中移除。

**4. 双向耦合。**`dpm_two_way = true` 时，每个子步对所在单元累加**阻力冲量**（扣除浮力—重力冲量，仅保留相间曳力）

$$
\mathbf S_c\ \mathrel{-}=\ \frac{\big[(\mathbf u_p^{s+1}-\mathbf u_p^s)-\mathbf g\frac{\rho_p-\rho_f}{\rho_p}\Delta t_s\big]\,m_pN_{\rm p}}{V_c\,\Delta t},
$$

作为连续相动量方程在下一流场步（外迭代中视为显式源项）的体积力。颗粒体积分数对连续相体积的挤占（$\alpha_c<1$）没有被考虑，所以只适用于稀疏两相流（体积分数 $\lesssim10^{-3}$，质量载荷可达 $O(1)$）。同时输出单元颗粒质量浓度场 $\sum m_pN_{\rm p}/V_c$。

**5. 当前实现未包含的物理。**颗粒传热/传质（第3.10.2节）、湍流分散与调制（第3.10.4节）、颗粒—颗粒碰撞、Magnus 与 Saffman 升力均未实现；颗粒方程的精度因此限于层流或平均流驱动的惯性输运，湍流两相流需要在 $\mathbf u_f$ 中叠加随机脉动（例如离散随机游走）后才可使用。

### 3.10.7 DPM 颗粒追踪算例描述与结果分析

本项目在 `src/flow/multiphase/DpmModel.hpp` 中实现了离散相颗粒追踪模块：对式（5.125）—（5.127）的拉格朗日速度方程采用**精确指数解析积分器**（在每个时间子步内冻结局部流场速度与阻力弛豫系数 $F_D$，解析积分指数松弛项 $\mathrm e^{-F_D\Delta t_{\mathrm{sub}}}$），从而在任意低 Stokes 数刚性阻力条件下均无条件稳定且消除显式 Euler 步长限制；同时集成非结构网格单元定位器、壁面弹性反射（支持恢复系数 $e$）/逃逸/捕获边界条件、可选双向动量反馈源项及逐时间步 CSV 轨迹记录。自动化验证 `make validate-multiphase` 中的两组 DPM 基准算例如下：

1. **静止气体单颗粒 Stokes 重力沉降解析验证（`dpm_stokes_settling`）**
   - **算例描述**：静止封闭方柱 $\Omega=[0,0.2]\times[0,1.0]\ \mathrm{m}^2$（$4\times20$ 网格，四壁无滑移），空气 $\rho_g=1.2\ \mathrm{kg/m^3}$、$\mu_g=1.8\times10^{-5}\ \mathrm{Pa\cdot s}$；在 $(0.1,0.9)\ \mathrm{m}$ 处静止释放单个球形颗粒（$d_p=100\ \mu\mathrm{m}$、$\rho_p=1000\ \mathrm{kg/m^3}$），启用纯 Stokes 阻力（$f_{\mathrm{drag}}=1$，颗粒弛豫时间 $\tau_p=\rho_p d_p^2/(18\mu_g)=0.030864\ \mathrm{s}$），重力 $g=-9.81\ \mathrm{m/s^2}$，流场步长 $\Delta t=0.02\ \mathrm{s}$（每步 20 个颗粒子步）推进至 $t=0.40\ \mathrm{s}$。精确解析速度与轨迹为
     $$v_y(t)=v_t\left(1-\mathrm e^{-t/\tau_p}\right),\qquad y(t)=y_0+v_t\left[t-\tau_p\left(1-\mathrm e^{-t/\tau_p}\right)\right],\qquad v_t=-\frac{\rho_p-\rho_g}{\rho_p}g\tau_p.$$
   - **结果与分析**：如图5.14左图所示，$t=0.40\ \mathrm{s}$ 时颗粒终态位置 $y=0.788368\ \mathrm{m}$ 与解析解完全重合，相对位置误差低至 **$2.03\times10^{-12}$**，终态沉降速度相对误差仅 **$2.94\times10^{-12}$**，达到机器精度量级，充分验证了指数解析积分器在刚性阻力松弛问题中的高精度与无条件稳定性。

2. **二维 Poiseuille 槽道流多粒径惯性弥散与壁面弹性反弹（`dpm_poiseuille_dispersion`）**
   - **算例描述**：水平槽道 $\Omega=[0,2.0]\times[0,0.2]\ \mathrm{m}^2$（$40\times16$ 网格），充分发展抛物线速度入口（$U_{\mathrm{mean}}=1.0\ \mathrm{m/s}$，$\rho_g=1.2\ \mathrm{kg/m^3}$，$\mu_g=1.8\times10^{-4}\ \mathrm{Pa\cdot s}$），上下壁无滑移，出口 $p=0$。在 $(0.05,0.16)\ \mathrm{m}$ 处以初始水平速度 $0.5\ \mathrm{m/s}$ 同时注入细（$150\ \mu\mathrm{m}$）、中（$300\ \mu\mathrm{m}$）、粗（$500\ \mu\mathrm{m}$）三种粒径颗粒包（$\rho_p=1000\ \mathrm{kg/m^3}$），采用非线性 Schiller–Naumann 阻力（式 5.128）与壁面弹性反射（恢复系数 $e=0.85$），追踪至 $t=1.50\ \mathrm{s}$。
   - **结果与分析**：如图5.14右图所示，不同 Stokes 数颗粒呈现鲜明的惯性分选特征：细颗粒（$150\ \mu\mathrm{m}$）弛豫时间短、随流性强，被抛物线高速核心流长距离挟带并在 $t=1.50\ \mathrm{s}$ 时到达 $(1.642,0.112)\ \mathrm{m}$；中、粗颗粒（$300/500\ \mu\mathrm{m}$）重力沉降占优，迅速穿越剪切流撞击下壁面（$y_{\min}=0.0000\ \mathrm{m}$）并按恢复系数 $e=0.85$ 发生逐次衰减的弹跳迁移，全程无穿壁泄漏或单元定位丢失。

![DPM 颗粒 Stokes 沉降解析检验与 Poiseuille 槽道多粒径弥散轨迹](../validation/figures/multiphase_dpm_validation.svg)

**图5.14** DPM 颗粒追踪验证：左图为 Stokes 重力沉降与解析轨迹对比（误差 $2.03\times10^{-12}$）；右图为 Poiseuille 槽道流中细/中/粗三类粒径颗粒的惯性弥散与下壁面弹性反弹轨迹。

至此，第3.8—3.10节所建立的四类多相流模型（VOF、ASM、Euler–Euler 与 DPM）已全部在 `src/flow/multiphase/` 中完成代码实现并通过 `make validate-multiphase` 全部 6 组基准检验（第3.8.9节图5.11—5.12、第3.9.9节图5.13、第3.10.7节图5.14，汇总数据见 `validation/multiphase_metrics.csv`）。

## 本章小结

多相流模型的选择首先取决于界面尺度和相间运动。VOF 通过体积分数输运和界面重构解析自由表面，CICSAM 属于代数压缩格式，PLIC 属于几何重构。ASM 用漂移速度补充混合物模型，Euler–Euler 分别求解各相方程并用阻力、升力、虚拟质量力和传质耦合，Euler–Lagrange 则追踪颗粒轨迹并把交换量反馈给连续相。

## 习题

1. 比较多相流与多组分流动中“不同物质”的数学描述，说明何时各相可以具有不同速度。
2. 从指示函数推导体积分数输运方程，并证明无源不可压缩条件下纯相单元应保持 $C_k=0$ 或1。
3. 推导式（5.101），说明为什么普通一阶迎风不适合长期保持清晰 VOF 界面。
4. 解释 CICSAM 中 HYPER-C 与 UQ 混合的作用，以及角度因子如何影响界面压缩。
5. 描述 PLIC 的重构和通量计算两个步骤。为什么几何通量通常比单元中心插值更有利于相体积守恒？
6. 从 $\mathbf U_{dr,k}=\mathbf U_k-\mathbf U_m$ 推导 ASM 动量方程中的漂移应力项。
7. 推导 Schiller–Naumann 阻力修正在 $Re>1000$ 时近似为 $0.0183Re$ 的条件。
8. 对 Euler–Euler 两相动量方程求和，说明共享压力和相间作用—反作用关系如何保证总动量一致。
9. 比较阻力、升力和虚拟质量力的物理来源及各自适用条件。
10. 从式（5.125）推导式（5.127），并验证 $F_D$ 的量纲。
11. 写出一个蒸发液滴的质量和能量更新步骤，说明蒸发潜热的符号及气相源项如何与之配对。
12. 为什么使用统计颗粒包时必须乘以颗粒包权重？若遗漏会造成什么结果？

## 延伸阅读

1. Hirt, C. W., and Nichols, B. D. Volume of fluid (VOF) method for the dynamics of free boundaries. *Journal of Computational Physics*, 1981, 39: 201–225.
2. Brackbill, J. U., Kothe, D. B., and Zemach, C. A continuum method for modeling surface tension. *Journal of Computational Physics*, 1992, 100: 335–354.
3. Ubbink, O., and Issa, R. I. A method for capturing sharp fluid interfaces on arbitrary meshes. *Journal of Computational Physics*, 1999, 153: 26–50.
4. Crowe, C. T., Schwarzkopf, J. D., Sommerfeld, M., and Tsuji, Y. *Multiphase Flows with Droplets and Particles*. 2nd ed., CRC Press, 2012.
5. Gaskell, P. H., and Lau, A. K. C. Curvature-compensated convective transport: SMART, a new boundedness-preserving transport algorithm. *International Journal for Numerical Methods in Fluids*, 1988, 8: 617–641.
6. Leonard, B. P. The ULTIMATE conservative difference scheme applied to unsteady one-dimensional advection. *Computer Methods in Applied Mechanics and Engineering*, 1991, 88: 17–74.
7. Noh, W. F., and Woodward, P. SLIC (Simple Line Interface Calculation). In *Proceedings of the Fifth International Conference on Numerical Methods in Fluid Dynamics*, Lecture Notes in Physics 59, Springer, 1976: 330–340.
8. Youngs, D. L. Time-dependent multi-material flow with large fluid distortion. In *Numerical Methods for Fluid Dynamics*, Academic Press, 1982: 273–285.
9. Rider, W. J., and Kothe, D. B. Reconstructing volume tracking. *Journal of Computational Physics*, 1998, 141: 112–152.
10. Scardovelli, R., and Zaleski, S. Analytical relations connecting linear interfaces and volume fractions in rectangular grids. *Journal of Computational Physics*, 2000, 164: 228–237.
11. Pilliod, J. E., and Puckett, E. G. Second-order accurate volume-of-fluid algorithms for tracking material interfaces. *Journal of Computational Physics*, 2004, 199: 465–502.
12. Roenby, J., Bredmose, H., and Jasak, H. A computational method for sharp interface advection. *Royal Society Open Science*, 2016, 3: 160405.
