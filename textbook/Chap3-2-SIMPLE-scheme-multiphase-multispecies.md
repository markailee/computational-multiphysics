# 第3章（续）多相流、多组分流动与化学反应

多相流和多组分流动都涉及多种物质，但二者采用的描述方式不同。多相流关注不同相之间的界面、相对运动和相间质量—动量—能量交换；多组分流动通常假设各组分在分子尺度上充分混合，重点描述浓度扩散、混合物物性和化学反应。两类问题都可以在压力基有限体积框架中求解，但需要增加体积分数、颗粒轨迹、组分质量分数和化学反应源项等方程。

本章依次介绍 VOF、代数滑移、Euler–Euler、Euler–Lagrange、多组分输运及化学反应模型。公式编号保留原稿，以便与配套讲义和验证资料对照。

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

代数方法直接使用单元体积分数构造界面通量。除 Downwind 和 STACS 等格式外，CICSAM 是任意网格上常用的压缩界面捕捉方法。

设 $U$ 为远上游单元、$D$ 为直接上游供体单元、$A$ 为下游受体单元。归一化变量定义为

$$
\widetilde C=\frac{C-C_U}{C_A-C_U},
\qquad
\widetilde C_U=0,\qquad \widetilde C_A=1.
\tag{5.103}
$$

归一化界面值 $\widetilde C_f$ 必须满足有界性约束；当 $0<\widetilde C_D<1$ 时，应使界面值处于供体值与1之间。HYPER-C 具有高压缩性：

$$
\widetilde C_{f,\mathrm{HYPER-C}}=
\begin{cases}
\widetilde C_D, & \widetilde C_D\le 0\ \text{或}\ \widetilde C_D\ge 1,\\[2pt]
\min\left(1,\dfrac{\widetilde C_D}{Co_f}\right), & 0<\widetilde C_D<1.
\end{cases}
\tag{5.104}
$$

但界面与流动方向接近相切时，过强压缩可能引起界面失真。CICSAM 在 HYPER-C 与较光滑的 ULTIMATE–QUICKEST（UQ）格式之间切换：

$$
\widetilde C_{f,\mathrm{UQ}}=
\begin{cases}
\widetilde C_D, & \widetilde C_D\le 0\ \text{或}\ \widetilde C_D\ge 1,\\[2pt]
\min\!\left(\dfrac{8Co_f\widetilde C_D+(1-Co_f)(6\widetilde C_D+3)}{8},\ \widetilde C_{f,\mathrm{HYPER-C}}\right), & 0<\widetilde C_D<1,
\end{cases}
$$

$$
\widetilde C_{f,\mathrm{CICSAM}}
=\gamma_f\widetilde C_{f,\mathrm{HYPER-C}}
+(1-\gamma_f)\widetilde C_{f,\mathrm{UQ}},
\tag{5.105}
$$

$$
\gamma_f=\min\left(k_\gamma\frac{1+\cos2\theta_f}{2},1\right),
\qquad
\cos\theta_f=\frac{|\mathbf d\cdot\mathbf n|}{|\mathbf d||\mathbf n|}.
\tag{5.106}
$$

其中 $\mathbf d$ 为界面两侧单元中心连线，$\mathbf n$ 为供体单元体积分数梯度方向，$k_\gamma$ 常取1；$k_\gamma=0$ 时退化为 UQ。得到 $\widetilde C_f$ 后，再反变换为 $C_f$ 并计算体积分数通量。

### 3.8.6 几何界面重构：SLIC 与 PLIC

几何方法先在混合单元内重构界面，再计算一个时间步内穿过界面的相体积。

- **SLIC** 用平行于某一坐标方向的直线或平面近似界面，构造简单，但方向性较强。
- **PLIC** 用任意方向的直线或平面近似界面，精度和界面形状表达能力更好。

PLIC 在单元内构造

$$
\mathbf n\cdot\mathbf x=d,
\qquad
\mathbf n\approx-\nabla C,
\tag{5.107}
$$

并选择距离 $d$，使平面一侧的相体积与已知 $C_kV_P$ 相等。可以枚举平面经过各顶点时的 $d_{\min}$、$d_{\max}$，再用割线法或求根算法确定 $d$。

随后，根据界面速度构造时间步内穿过某一单元面的输运多面体，计算其中属于第 $k$ 相的几何体积。该体积就是界面相通量。PLIC 通常比代数方法更锐利，在高曲率和较大时间步下更有利于保持相体积，但三维任意多面体上的几何求交、体积计算和并行实现明显更复杂。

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

### 3.8.8 VOF 界面捕捉算例描述与结果分析

本项目在 `src/flow/multiphase/VofModel.hpp` 中实现了第3.8.5节的 CICSAM 压缩有界对流格式（按式 5.104—5.106 混合 HYPER-C 与 UQ，并辅以局部时间子步控制 $Co_{\mathrm{VOF}}$ 保证 $0\le C\le 1$ 及体积守恒），同时实现了 Francois 等人（2006）的**平衡力连续表面张力（Balanced-Force CSF）**——将面心表面张力 $\sigma\kappa_f(C_N-C_O)/\delta_f$ 与变密度重力项 $-\Delta p+\rho_f\mathbf g\cdot\mathbf d_{PN}$ 采用同一套面—体一致 Green 恒等式重构，并与 Rhie–Chow 界面跳变和静水压边界条件（`fixedFluxPressure`）严格配对。自动化验证 `make validate-multiphase` 中的两组 VOF 基准算例如下：

1. **二维静止圆形液滴 Young–Laplace 压差与寄生流检验（`vof_static_droplet`）**
   - **算例描述**：无重力单位正方形密闭域 $\Omega=[0,1]\times[0,1]\ \mathrm{m}^2$（$40\times40$ 均匀四边形网格，四壁无滑移），中心 $(0.5,0.5)$ 处初始化半径 $R=0.25\ \mathrm{m}$ 的圆形液滴（$C=1$）；液相 $\rho_l=100\ \mathrm{kg/m^3}$、$\mu_l=1.0\ \mathrm{Pa\cdot s}$，气相 $\rho_g=10\ \mathrm{kg/m^3}$、$\mu_g=0.5\ \mathrm{Pa\cdot s}$，表面张力系数 $\sigma=1.0\ \mathrm{N/m}$，对体积分数作 3 次平滑后求取界面法向与曲率。二维平衡态下液滴内外精确压差由 Young–Laplace 公式给出：$\Delta P_{\mathrm{exact}}=\sigma/R=1.0/0.25=4.0\ \mathrm{Pa}$，理论流速处处为零。
   - **结果与分析**：如图5.11所示，求解器测得液滴内外平均压差 $\Delta P=3.9981\ \mathrm{Pa}$，相对解析值误差仅 **$0.049\%$**；最大数值寄生流速被抑制在 $u_{\mathrm{parasitic}}=8.75\times10^{-3}\ \mathrm{m/s}$，液滴体积守恒偏差 $8.99\times10^{-5}$。这直接验证了平衡力 CSF 格式的关键机制：只有当表面张力通量与压力梯度在面心处采用完全相同的离散差分模板时，二者才能在离散意义下精确平衡，从而避免非平衡体心插值引发剧烈的界面伪涡流。

![VOF 静止液滴 Young-Laplace 压差与平衡力 CSF 寄生流验证](../validation/figures/multiphase_vof_droplet.svg)

**图5.11** VOF + Balanced-Force CSF 静止液滴验证：跨界面压力跳跃与 Young–Laplace 理论值 $\Delta P=\sigma/R=4.0\ \mathrm{Pa}$ 误差仅 $0.049\%$。

2. **二维重力溃坝自由表面演进（`vof_dambreak_2d`）**
   - **算例描述**：矩形槽道 $\Omega=[0,0.4]\times[0,0.25]\ \mathrm{m}^2$（$48\times30$ 网格），左下角初始化宽 $a=0.1\ \mathrm{m}$、高 $0.2\ \mathrm{m}$ 的静水柱（$\rho_w=1000\ \mathrm{kg/m^3}$、$\mu_w=0.02\ \mathrm{Pa\cdot s}$），其余区域为空气（$\rho_a=10\ \mathrm{kg/m^3}$、$\mu_a=0.001\ \mathrm{Pa\cdot s}$），重力 $g=-9.81\ \mathrm{m/s^2}$、$\sigma=0$。左/右/底壁面采用滑移条件，顶部为大气定压出口（$p=0,\ C=0$）。采用 CICSAM（$k_\gamma=1.0$、子步上限 $Co_{\mathrm{VOF}}=0.2$）与后向 Euler 时间推进（$\Delta t=0.0025\ \mathrm{s}$ 至 $t=0.20\ \mathrm{s}$）。
   - **结果与分析**：如图5.12所示，水柱在重力驱动下迅速坍塌并沿底壁向右推进，$t=0.20\ \mathrm{s}$ 时水舌前锋无量纲位置达到 $x_{\mathrm{toe}}/a=3.708$（因底壁采用理想滑移边界且忽略壁面摩擦阻力，前锋略快于 Martin–Moyce 无滑移实验参考值 $2.95$，符合物理预期）。在整个剧烈变形过程中，自由表面保持锐利（仅跨越 $1\text{–}2$ 层网格），体积分数严格有界于 $C\in[0.000,1.000]$，且全局液相总体积守恒相对误差低至 **$2.26\times10^{-15}$**（机器精度）。

![VOF CICSAM 二维溃坝自由表面形态演进](../validation/figures/multiphase_vof_dambreak.svg)

**图5.12** VOF CICSAM 二维溃坝自由表面演进与底壁静水压力分布：界面保持锐利有界（$C\in[0,1]$），全过程相体积守恒误差低至 $2.26\times10^{-15}$。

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

### 3.9.7 ASM 与 Euler–Euler 批量沉降算例描述与结果分析

本项目在 `src/flow/multiphase/AlgebraicSlipModel.hpp` 与 `EulerEulerModel.hpp` 中分别实现了代数滑移混合物模型与 Euler–Euler 双流体模型：前者基于 Manninen 局域平衡滑移关系（式 5.114）、Schiller–Naumann 阻力关联（式 5.115）与漂移应力散度（式 5.110）耦合混合物动量方程；后者对两相动量方程采用**无相消误差的精确代数部分消元算法（PEA）**（对角耦合行列式 $\Delta=d_0d_1+K_{01}(d_0+d_1)>0$，在任意强曳力下无条件稳定），并以相连续性减除后的非守恒迎风对流确保分散相体积分数 $C_p\to 0$ 时离散矩阵严格维持 M-矩阵对角占优与有界性。

**验证算例：一维 Kynch 液固批量沉降柱（`asm_settling_column` 与 `euler_euler_settling`）**

- **算例描述**：竖直沉降柱 $\Omega=[0,0.1]\times[0,1.0]\ \mathrm{m}^2$（$4\times40$ 均匀网格），连续液相 $\rho_q=1000\ \mathrm{kg/m^3}$、$\mu_q=0.01\ \mathrm{Pa\cdot s}$，分散固相颗粒 $\rho_p=2500\ \mathrm{kg/m^3}$、$\mu_p=0.05\ \mathrm{Pa\cdot s}$、粒径 $d_p=5.0\times10^{-4}\ \mathrm{m}$，密堆积极限 $C_{\max}=0.63$。初始时刻 $y\in[0,0.8]\ \mathrm{m}$ 区域充满均匀悬浮液（$C_p=0.05$），上部 $y\in(0.8,1.0]\ \mathrm{m}$ 为清液（$C_p=0$），流体与颗粒均静止；底部无滑移，两侧滑移，顶部定静压 $p=0$。重力 $g=-9.81\ \mathrm{m/s^2}$，采用后向 Euler 推进（$\Delta t=0.2\ \mathrm{s}$ 至 $t=8.0\ \mathrm{s}$）。由 Kynch 批量沉降理论，恒浓区内部将迅速达到重力—浮力—曳力平衡的终端相对沉降速度，上方清液界面以稳态速率向下移动，底部则因固相堆积形成高浓度压缩床层。
- **结果与分析**：定量对比列于下表，浓度分布与相对速度演进见图5.13。

| 沉降算例与模型 | 稳态相对/滑移速度（数值 vs. 解析） | 速度相对误差 | $t=8\ \mathrm{s}$ 清液锋面 $y_{\mathrm{front}}$（理论参考） | 底部浓缩床层 $C_p$ | 固相总体积守恒误差 |
|---|---|---:|---|---:|---:|
| `asm_settling_column`（ASM） | $0.015849\ \mathrm{m/s}$ vs. $0.015849\ \mathrm{m/s}$ | $2.35\times10^{-7}$（$0.000\%$） | $0.690\ \mathrm{m}$（参考 $0.673\ \mathrm{m}$） | $0.251$ | $9.76\times10^{-15}$ |
| `euler_euler_settling`（Euler–Euler） | $0.017110\ \mathrm{m/s}$ vs. $0.017110\ \mathrm{m/s}$ | $4.20\times10^{-6}$（$0.0004\%$） | $0.681\ \mathrm{m}$（参考 $0.663\ \mathrm{m}$） | $0.277$ | $1.65\times10^{-14}$ |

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

### 3.10.6 DPM 颗粒追踪算例描述与结果分析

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

至此，第3.8—3.10节所建立的四类多相流模型（VOF、ASM、Euler–Euler 与 DPM）已全部在 `src/flow/multiphase/` 中完成代码实现并通过 `make validate-multiphase` 全部 6 组基准检验（第3.8.8节图5.11—5.12、第3.9.7节图5.13、第3.10.6节图5.14，汇总数据见 `validation/multiphase_metrics.csv`）。

## 3.11 多组分气体流动

### 3.11.1 多组分问题的类型

多组分流动假设组分之间相互扩散并充分混合，浓度梯度驱动的传质通常用 Fick 定律描述。根据组分对流场的影响，可分为：

1. **稀组分被动输运**：主体流动几乎不受组分影响，如低浓度污染物扩散；
2. **不可压缩或低马赫变密度混合物**：各组分影响密度、黏度等物性，进而影响主体流动；
3. **可压缩多组分气体**：状态方程、能量和扩散通量均与组分耦合，还需要考虑组分焓输运和化学反应。

多相流中的“相”可以具有清晰界面和不同速度，而多组分模型中的各组分通常共享同一个混合物速度，并以扩散速度相对混合物运动。

### 3.11.2 组分守恒与扩散通量

设 $y_k$ 为第 $k$ 种组分质量分数，则

$$
\sum_{k=1}^Ny_k=1,
\qquad
\frac{\partial\rho y_k}{\partial t}
+\nabla\cdot(\rho\mathbf Vy_k)
=-\nabla\cdot\mathbf j_k+\dot\omega_k,
\tag{5.137}
$$

其中 $\dot\omega_k$ 为单位时间、单位体积的组分质量净生成率。简单 Fick 扩散写为

$$
\mathbf j_k=-\rho D_{k,mix}\nabla y_k,
\qquad
\sum_k\mathbf j_k=0.
\tag{5.138}
$$

所有组分方程相加应回到总质量方程，因此 $\sum_k\dot\omega_k=0$。实际多组分扩散可能需要 Maxwell–Stefan 方程，简单 Fick 形式还需修正最后一个组分的扩散通量，以保证 $\sum_k\mathbf j_k=0$。数值上可只独立求解 $N-1$ 个组分并计算最后一个组分，或在归一化时保持总质量一致，不能依靠反复裁剪负浓度来获得形式上合理的结果。

### 3.11.3 不可压缩变密度多组分流动

混合物连续性和动量方程为

$$
\frac{\partial\rho}{\partial t}
+\nabla\cdot(\rho\mathbf V)=0,
\tag{5.139}
$$

$$
\rho\frac{\mathrm DV_i}{\mathrm Dt}
=-\frac{\partial p}{\partial x_i}
+\frac{\partial\tau_{ij}}{\partial x_j}
+(\rho-\rho_0)g_i.
\tag{5.140}
$$

密度和黏度由组分决定，例如

$$
\rho=\rho(y_1,\ldots,y_N,T),
\qquad
\mu=\mu(y_1,\ldots,y_N,T),
\qquad
D_{k,mix}=D_{k,mix}(y_1,\ldots,y_N,T,p).
\tag{5.141}
$$

低马赫条件下，可沿用热膨胀流动的散度源项：

$$
\nabla\cdot\mathbf V=-\frac1\rho\frac{\mathrm D\rho}{\mathrm Dt}.
\tag{5.142}
$$

求解时，先用预估压力求速度，再把组分—密度变化和试探速度质量残差共同引入压力修正方程。SIMPLE 的主要流程不变，但密度和扩散系数必须随组分更新。

### 3.11.4 可压缩多组分控制方程

可压缩多组分气体必须联立总质量、动量、组分和能量守恒。采用前文 $\mathbf j_k$ 为组分扩散质量通量、$\dot\omega_k$ 为组分质量净生成率的记号，并满足 $\sum_k\mathbf j_k=0$、$\sum_k\dot\omega_k=0$，控制方程可概括为

$$
\frac{\partial\rho}{\partial t}+\nabla\cdot(\rho\mathbf V)=0,
$$

$$
\frac{\partial\rho\mathbf V}{\partial t}
+\nabla\cdot(\rho\mathbf V\otimes\mathbf V)
=-\nabla p+\nabla\cdot\boldsymbol\tau+\rho\mathbf f,
$$

$$
\frac{\partial\rho y_k}{\partial t}
+\nabla\cdot(\rho\mathbf Vy_k)
=-\nabla\cdot\mathbf j_k+\dot\omega_k .
$$

选择能量变量时应区分流动类型：组分扩散主导的等温低马赫模型可只求解组分方程，低马赫非等温模型可使用静焓；具有显著压缩功、动能变化或激波的可压缩多组分流动应求解总能或总焓。定义总比焓

$$
H=\sum_ky_kh_k+\frac12|\mathbf V|^2,
\qquad
h_k=h_{f,k}^0+\int_{T_0}^Tc_{p,k}(T')\,\mathrm dT',
\tag{5.143}
$$

其中 $h_{f,k}^0$ 为参考生成焓，积分部分为显焓。对应的总焓方程为

$$
\frac{\partial\rho H}{\partial t}
+\nabla\cdot(\rho\mathbf VH)
=\frac{\partial p}{\partial t}
+\nabla\cdot\left(\lambda\nabla T-\sum_kh_k\mathbf j_k\right)
+\nabla\cdot(\boldsymbol\tau\cdot\mathbf V)
+\rho\mathbf f\cdot\mathbf V+S_q .
\tag{5.144}
$$

右端依次是非定常压力项、热传导、组分扩散携带的焓、黏性功、体积力功和外加热源。组分扩散不能简单忽略：即使 $\sum_k\mathbf j_k=0$，由于各组分 $h_k$ 不同，$\sum_kh_k\mathbf j_k$ 一般并不为零。若采用湍流封闭，还应以一致的有效热通量加入湍流热输运和组分焓扩散模型。

**式（5.144）不再含独立的化学反应热源。** 因为 $h_k$ 已包含生成焓，反应引起的化学能变化通过 $y_k$ 和 $h_k$ 的变化进入总焓；再附加 $-\sum_kh_{f,k}^0\dot\omega_k$ 会重复计算反应热。只有改用显焓 $\widetilde h_k=h_k-h_{f,k}^0$ 和 $\widetilde H=\sum_ky_k\widetilde h_k+|\mathbf V|^2/2$ 时，才把生成焓基准差移到源项，此时方程使用 $-\sum_k\widetilde h_k\mathbf j_k$ 的扩散项，并出现 $-\sum_kh_{f,k}^0\dot\omega_k$。两种写法等价，但焓定义、扩散通量和源项必须成套切换。

理想气体混合物满足

$$
p=\rho R_{mix}T,
\qquad
R_{mix}=R_u\sum_k\frac{y_k}{M_k}
=\frac{R_u}{M_{mix}},
\tag{5.145}
$$

其中 $M_k$ 为摩尔质量，$R_u$ 为通用气体常数，$M_{mix}^{-1}=\sum_ky_k/M_k$。总焓求解后，温度由非线性代数关系

$$
H-\frac12|\mathbf V|^2=\sum_ky_kh_k(T)
$$

恢复。变比热时可采用 $T^{m+1}=T^m+[H-|\mathbf V|^2/2-\sum_ky_kh_k(T^m)]/c_{p,mix}(T^m)$ 的牛顿迭代，其中 $c_{p,mix}=\sum_ky_kc_{p,k}$；随后由最新 $p,T,y_k$ 更新密度和物性。定温进口给定 $H_b=\sum_ky_{k,b}h_k(T_b)+|\mathbf V_b|^2/2$，绝热壁面则约束静温梯度而非笼统地令总焓梯度为零。

分离式 SIMPLE 中，组分、动量和总焓方程必须使用同一套压力修正后界面质量流量，内部面的对流与扩散通量分别守恒。外迭代收敛时还应检查 $\sum_ky_k=1$、$\sum_k\mathbf j_k=0$、$H=\sum_ky_kh_k+|\mathbf V|^2/2$、状态方程以及整体质量和能量平衡；只检查温度或浓度残差不足以证明可压缩多组分耦合已经收敛。

### 3.11.5 混合物物性

Wilke 规则可估算混合黏度：

$$
\mu=\sum_k\frac{x_k\mu_k}{\Phi_k},
\qquad
\Phi_k=\sum_lx_l\phi_{kl},
\tag{5.146}
$$

$$
\phi_{kl}=\frac{\left[1+(\mu_k/\mu_l)^{1/2}(M_l/M_k)^{1/4}\right]^2}
{\sqrt8(1+M_k/M_l)^{1/2}},
\tag{5.147}
$$

其中 $x_k$ 为摩尔分数。一种简单的导热系数混合规则为

$$
\lambda=\frac12\left[\sum_kx_k\lambda_k
+\left(\sum_k\frac{x_k}{\lambda_k}\right)^{-1}\right].
\tag{5.148}
$$

由 Chapman–Enskog 理论得到二元扩散系数后，多组分有效扩散系数可近似为

$$
D_{k,mix}=\frac{1-x_k}
{\displaystyle\sum_{l\ne k}\frac{x_l}{D_{kl}}}.
\tag{5.149}
$$

这些混合规则具有各自的适用条件；高压、强非理想或极端物性体系应采用更完整的热物性模型。

### 3.11.6 多组分求解流程

一种 $N$ 组分可压缩分离式求解过程为：

1. 求解可压缩 Navier–Stokes 方程，得到速度和压力；
2. 在密度暂时固定的条件下求解组分输运方程，并保证质量分数归一和扩散通量相容；
3. 更新 $\rho$、$R_{mix}$、$\mu_{eff}$、$\lambda_{eff}$ 和 $D_{k,mix}$；
4. 求解包含组分焓扩散的总焓方程；仅在显焓基准下加入相应的生成焓反应源项，随后恢复温度；
5. 求解湍流方程并更新有效黏度和扩散系数；
6. 重复至速度、压力、组分、温度和物性收敛。

不可压缩变密度驱动方腔、丙烷—空气同轴射流等验证问题表明，除速度和浓度云图外，还应比较截面组分剖面、轴向速度、混合长度和整体组分质量守恒。

### 3.11.7 扩散通量修正的离散一致性

为了保证所有组分方程之和严格回到总质量方程，可以给未修正的 Fick 通量增加一个共同的一致性修正：

$$
\mathbf j_k^0=-\rho D_{k,mix}\nabla y_k,
\qquad
\mathbf j_k=\mathbf j_k^0+y_k\sum_{l=1}^{N}\rho D_{l,mix}\nabla y_l .
\tag{5.149a}
$$

由于 $\sum_k y_k=1$，立即可得

$$
\sum_k\mathbf j_k
=-\sum_k\rho D_{k,mix}\nabla y_k
+\left(\sum_ky_k\right)\sum_l\rho D_{l,mix}\nabla y_l=0.
\tag{5.149b}
$$

该修正是混合物平均近似的一种数值封闭，并不等价于完整 Maxwell–Stefan 方程，也不能产生后者可能出现的逆向扩散、渗透扩散或扩散障壁。若只求解 $N-1$ 个方程，则最后一个组分的通量必须由 $-\sum_{k<N}\mathbf j_k$ 计算，不能同时又随意指定一个独立的末组分扩散通量。

本项目当前实现求解前 $N-1$ 个修正组分方程，并由 $y_N=1-\sum_{k<N}y_k$ 直接计算末组分。末组分不再独立求解，其扩散通量由 $-\sum_{k<N}\mathbf j_k$ 封闭；其扩散系数仍参与其他组分的修正式（5.149a）。修正式的第二项在 SIMPLE 外迭代中显式延迟。对每个内部面只构造一次带方向的修正通量 $J^c_{k,f}$，在拥有者单元右端加入 $-J^c_{k,f}$，在邻居单元右端加入 $+J^c_{k,f}$，因此内部面通量成对抵消。修正通量使用与未修正扩散项相同的法向梯度和非正交分解，湍流扩散系数也包含在同一封闭中。边界处采用与标量方程一致的 Dirichlet 或零法向扩散通量处理，末组分的边界值同样由质量分数约束计算。

这种约束形式避免了同时求解全部 $N$ 个显式修正方程时可能出现的非物理组成定点。只要速度质量通量满足离散连续性，前 $N-1$ 个方程和末组分质量约束相加就与总质量方程一致。外迭代收敛判据仍必须同时包括所有组分的更新量、$\max_P|\sum_k y_{k,P}-1|$ 和质量分数上下界。不能通过每一步大幅裁剪负值来伪造有界性；高阶对流产生的显著越界应通过限制器、网格或格式选择处理。

### 3.11.8 材料模块与多相/多组分软件框架

材料模型与输运方程应分离。材料层只根据局部状态计算物性，不拥有速度、压力、体积分数或组分方程；输运层则不应包含某一套具体气体混合规则。本项目采用以下统一 SI 接口：

| 接口数据 | 含义与单位 |
|---|---|
| `MaterialState::temperature` | 温度 $T$，K |
| `MaterialState::pressure` | 热力学绝对压力，Pa；不同于不可压缩 SIMPLE 的表压或压力修正 |
| `MaterialState::massFractions` | 组分质量分数 $y_k$ |
| `MaterialState::volumeFractions` | 相体积分数 $C_k$ |
| `SpeciesProperties::molarMass` | 摩尔质量，kg/mol |
| `SpeciesProperties::formationEnthalpy` | 参考温度 $T_{\mathrm{ref}}$ 下的质量生成焓 $h_{f,k}^0$，J/kg |
| `SpeciesProperties::specificHeatSlope` | 线性比热容斜率 $c_{p,k}'$，J/(kg·K²) |
| `MaterialProperties::density` | 密度，kg/m³ |
| `MaterialProperties::viscosity` | 动力黏度，Pa·s |
| `MaterialProperties::thermalConductivity` | 导热系数，W/(m·K) |
| `MaterialProperties::specificHeatCapacity` | 质量定压比热容，J/(kg·K) |
| `MaterialProperties::gasConstant` | 混合物比气体常数 $R_{mix}$，J/(kg·K) |
| `MaterialProperties::speciesDiffusivities` | 分子扩散系数，m²/s |

`src/material/` 中实现三类相互独立的材料模型：

1. `ConstantMaterial`：常密度、常黏度纯流体，保持原有算例兼容；
2. `IdealGasMixture`：根据式（5.145）计算密度与 $R_{mix}$，按 Wilke 规则计算黏度，按式（5.148）计算导热系数，按质量加权计算 $c_{p,mix}(T)$ 及包含生成焓 $h_{f,k}^0$ 的混合物比焓 $h(T,\mathbf y)$，并提供牛顿—拉夫森反演 $T(h,\mathbf y)$；扩散系数可选择常数或式（5.149）的混合物平均近似；
3. `VolumeFractionMixture`：以 $C_k$ 加权计算 $\rho_m=\sum C_k\rho_k$、$\mu_m=\sum C_k\mu_k$ 和可选热物性（导热系数与比热容），并与 `VofModel`、`AlgebraicSlipModel`、`EulerEulerModel` 直接联动。

式（5.149）在纯组分极限下分子和分母同时趋于零。当前代码在该极限采用对应组分的已配置参考扩散系数，以避免奇异值；这只是数值极限处理，高压或非理想体系仍需更完整的扩散模型。

`src/flow/MultiSpeciesModel.*` 负责质量分数场、边界、时间历史、对流—扩散、零和修正通量 $J_{k,f}$、湍流 Schmidt 数、化学源项接入与收敛诊断；`src/flow/EnergyModel.*` 负责可压缩总焓（式 5.144）或显焓（式 5.155）方程及守恒型组分焓扩散面通量 $-\nabla\cdot\sum_k h_k\mathbf j_{k,eff}$；`src/flow/TurbulenceModel.*` 通过 `setProperties(...)` 接受局部变密度和变黏度场 $(\rho,\rho^n,\rho^{n-1},\mu)$ 并向燃烧模型提供局部湍流混合频率；`src/flow/ChemistryModel.*` 封装多步 Arrhenius/基元可逆动力学、EDM、FR/ED、EDC 与 PaSR 燃烧模型；`src/flow/multiphase/` 定义统一的 `MultiphaseModel` 生命周期和 `MultiphaseContext`，并分别给出 `VofModel`、`AlgebraicSlipModel`、`EulerEulerModel`、`DpmModel` 接口。上下文只传递网格、场、质量通量、材料和多组分模块的只读或受控访问，不让某一多相模型继承或修改 SIMPLE 内部矩阵。

当前 `SimpleSolver` 的模块调用顺序为：

1. 初始化材料、能量、湍流、多组分、化学反应和可选多相模块；
2. 瞬态且启用刚性算子分裂（`chemistry_ode = true`）时，在时间步初先对每单元执行自适应二阶中点 ODE 化学积分；
3. 外迭代开始，保存速度、密度及各标量模块上一次迭代的场；
4. 求解动量预测和压力修正（可压缩流含 $\partial\rho/\partial p$ 对角项与迎风密度通量），更新混合物界面质量通量；
5. 调用可选多相模块，随后以当前 $(\rho,\mu)$ 更新并求解可选湍流方程（$k$–$\varepsilon$ 或 SST $k$–$\omega$）；
6. 在非分裂模式下按当前 $(p,T,\mathbf y,\rho,\mu,k,\varepsilon/\omega)$ 计算化学反应源项与 Patankar 线性化系数；
7. 求解前 $N-1$ 个组分输运方程并由 $y_N=1-\sum_{k<N}y_k$ 封闭末组分，在可压缩耦合下刷新混合物物性并存储严格零和的界面扩散通量 $J_{k,f}$；
8. 求解包含组分焓扩散项的总焓或显焓能量方程，牛顿反演更新温度 $T$ 并刷新状态方程密度与物性；
9. 同时检查速度、压力、连续性、湍流、组分更新量、$\max_P|\sum_k y_{k,P}-1|$、质量分数上下界、温度与密度变化量，必要时继续外迭代；
10. 时间步收敛后统一推进各模块的时间历史。

在软件架构上，当前求解器已完整覆盖四类工作路径：（1）不可压缩常密度下的**惰性组分被动耦合**（`flow_model = incompressible`）；（2）**可压缩多组分变密度流动、变物性 RANS 湍流与化学反应燃烧耦合**（`flow_model = compressible`, `flow_coupling = compressible`）；（3）**四类多相流模型（VOF、ASM、Euler–Euler、DPM）**（详见第3.10.6节）。完整 Maxwell–Stefan 矩阵扩散与多相化学反应仍作为后续扩展方向。

### 3.11.9 多组分输运、物性与非反应可压缩算例描述与结果分析

本节通过 `make validate-multispecies`（10 组被动多组分与物性算例）和 `make validate-reacting` 中的两组非反应可压缩多组分算例，分层检验 Fick 扩散、零和通量修正、BDF2 瞬态输运、Wilke 混合规则、理想气体多组分状态方程及组分焓扩散项（式 5.144）：

1. **二元 Stefan 管稳态对流—扩散（`stefan_coarse/medium/fine`）**
   - **算例描述**：长 $L=0.1\ \mathrm{m}$ 管段（40 / 80 / 160 均匀单元），等摩尔质量常密度（$\rho=1\ \mathrm{kg/m^3}$）二元理想气体，$D=2\times10^{-5}\ \mathrm{m^2/s}$，两端固定 $y_{A,0}=0.8$、$y_{A,L}=0.1$；载体组分 $B$ 净通量为零诱导 Stefan 对流速度
     $$U=\frac{D}{L}\ln\frac{1-y_{A,L}}{1-y_{A,0}}=3.0081548\times10^{-4}\ \mathrm{m/s},\qquad y_A(x)=1-(1-y_{A,0})\exp\!\left(\frac{Ux}{D}\right),\qquad y_B=1-y_A.\tag{5.149c}$$
   - **结果与分析**：采用无限制二阶迎风格式，三套网格相对 $L_2$ 误差由 $5.763\times10^{-4}\to 1.393\times10^{-4}\to \mathbf{3.423\times10^{-5}}$（图5.15），实测收敛阶 **$2.025$**，质量分数归一误差为精确零。

2. **不等扩散系数零和通量修正检验（`correction_coarse/medium/fine`）**
   - **算例描述**：无宏观流动（$U=0$）二元混合气，故意设 $D_A=2\times10^{-5}\ \mathrm{m^2/s}\ne D_B=5\times10^{-6}\ \mathrm{m^2/s}$（$4:1$ 差异），$y_0=0.8$、$y_L=0.1$。由式（5.149a）零和修正得有效非线性扩散通量 $J_A=-\rho[D_A(1-y_A)+D_By_A]\mathrm dy_A/\mathrm dx=\text{常数}$，积分得到隐式解析剖面：
     $$\frac{x}{L}=\frac{D_A(y_A-y_0)+\frac12(D_B-D_A)(y_A^2-y_0^2)}{D_A(y_L-y_0)+\frac12(D_B-D_A)(y_L^2-y_0^2)}.\tag{5.149e}$$
   - **结果与分析**：如图5.16所示，由于高浓度区 $D_B$ 权重增大、低浓度区 $D_A$ 权重增大，剖面呈现显著上凸非线性弯曲（与未修正 Fick 的直线截然不同）。三套网格均在 51–52 步外迭代内收敛，相对 $L_2$ 误差从 $6.600\times10^{-4}\to 1.653\times10^{-4}\to \mathbf{4.136\times10^{-5}}$，实测阶 **$1.999$**，直接证实了末组分扩散系数经由延迟修正通量 $J_{k,f}^c$ 参与前 $N-1$ 组分平衡的离散精确性。

3. **三组分瞬态误差函数扩散（`diffusion_coarse/medium/fine`）**
   - **算例描述**：长 $0.1\ \mathrm{m}$ 区域（50 / 100 / 200 单元），三等摩尔质量组分初始 $(y_A,y_B,y_C)=(0.2,0.3,0.5)$，$t>0$ 时左端突变为 $(0.6,0.2,0.2)$，$D=10^{-3}\ \mathrm{m^2/s}$，采用 BDF2（$\Delta t\propto h^2$：25 / 100 / 400 步）推进至 $t=0.005\ \mathrm{s}$，对照半无限域解析解：
     $$y_k(x,t)=y_{k,b}+(y_{k,0}-y_{k,b})\operatorname{erf}\!\left(\frac{x}{2\sqrt{Dt}}\right).\tag{5.149d}$$
   - **结果与分析**：如图5.17所示，细网格相对 $L_2$ 误差降至 **$2.283\times10^{-4}$**（收敛阶 **$2.027$**），全过程 $\max|\sum y_k-1|=0$。

4. **理想气体与 Wilke 混合规则校核（`air_properties`）**
   - **算例描述与结果**：对 $300\ \mathrm{K}$、$101325\ \mathrm{Pa}$ 下摩尔分数 $0.79/0.21$ 的 $\mathrm{N_2/O_2}$ 均匀混合气（质量分数 $0.767082/0.232918$），求解器输出的混合密度（$1.171958\ \mathrm{kg/m^3}$）、Wilke 黏度（$1.8189\times10^{-5}\ \mathrm{Pa\cdot s}$）、导热系数（$0.026045\ \mathrm{W/(m\cdot K)}$）及定压比热（$1011.58\ \mathrm{J/(kg\cdot K)}$）与独立公式的最大相对误差均 $\le\mathbf{3.04\times10^{-13}}$。

5. **可压缩多组分等熵收缩喷管与不等比热组分焓扩散（`ms_nozzle` 与 `enthalpy_diffusion`）**
   - **算例描述**：(a) `ms_nozzle` 将第3.7.7节收敛喷管扩展为 $\mathrm{He}\text{–}\mathrm{O_2}\text{–}\mathrm{N_2}$ 三元理想气体（质量分数 $5\%/22\%/73\%$，轻质氦气将混合比热比提升至 $\gamma=1.448$、气体常数增大至 $R_{\mathrm{mix}}=377.7\ \mathrm{J/(kg\cdot K)}$），入口 $120\ \mathrm{m/s}, 300\ \mathrm{K}$（$M\approx0.30$），出口按多组分等熵关系加速至 $M\approx0.82$；(b) `enthalpy_diffusion` 构造长 $0.1\ \mathrm{m}$ 零流速变密度一维管段，两端固定 $T(0)=300\ \mathrm{K}, y_A(0)=0.9$ 与 $T(0.1)=600\ \mathrm{K}, y_A(0.1)=0.1$，设等摩尔质量、等导热系数（$\lambda=0.04$）与等扩散系数（$D=5\times10^{-5}$），唯独两物种比热相差两倍（$c_{p,A}=2000\ne c_{p,B}=1000\ \mathrm{J/(kg\cdot K)}$），用于孤立检验式（5.144）中的组分焓扩散项 $-\nabla\cdot\sum_k h_k\mathbf j_k$。
   - **结果与分析**：如图5.18所示，`ms_nozzle` 细网格压力与温度相对 $L_2$ 误差分别为 **$1.08\%$** 与 **$0.0598\%$**，质量不平衡 $8.88\times10^{-16}$。如图5.19所示，在 `enthalpy_diffusion` 中，虽然宏观速度为零且 $\mathbf j_A+\mathbf j_B=0$，但高比热组分 $A$ 向高温侧扩散、低比热组分 $B$ 向低温侧扩散的净焓输运导致中点静温较纯导热直线显著下凹 **$-29.35\ \mathrm{K}$**！求解器与独立耦合变密度 BVP 解析参考解的高度吻合（温度 $L_2=4.14\times10^{-5}$、组分 $L_2=7.72\times10^{-5}$）证明了保守型内部面焓扩散通量组装的精确性。

| 多组分验证算例 | 网格与物理机制 | 关键误差指标 | 实测阶 / 归一守恒 |
|---|---|---:|---|
| 二元 Stefan 管（`stefan_*`） | 40 / 80 / 160 单元，Stefan 对流—扩散 | 细网 $L_2=3.423\times10^{-5}$ | 收敛阶 $2.025$，$\max|\sum y_k-1|=0$ |
| 不等扩散通量修正（`correction_*`） | 40 / 80 / 160 单元，$D_A/D_B=4$ 零和修正 | 细网 $L_2=4.136\times10^{-5}$ | 收敛阶 $1.999$，$\max|\sum y_k-1|=0$ |
| 三组分瞬态扩散（`diffusion_*`） | 50 / 100 / 200 单元，BDF2 误差函数 | 细网 $L_2=2.283\times10^{-4}$ | 收敛阶 $2.027$，$\max|\sum y_k-1|=0$ |
| 空气 Wilke 物性（`air_properties`） | $\mathrm{N_2/O_2}$ 理想气体混合规则 | 物性误差 $\le 3.04\times10^{-13}$ | 机器精度校验 |
| 三元可压缩喷管（`ms_nozzle`） | $\mathrm{He}\text{–}\mathrm{O_2}\text{–}\mathrm{N_2}$ 变物性等熵流 | $p\ L_2=1.08\%$，$T\ L_2=0.0598\%$ | 质量不平衡 $8.88\times10^{-16}$ |
| 组分焓扩散（`enthalpy_diffusion`） | $c_{p,A}=2c_{p,B}$ 零流速对向扩散 | $T\ L_2=4.14\times10^{-5}$，$Y_A\ L_2=7.72\times10^{-5}$ | 准确捕捉 $-29.35\ \mathrm{K}$ 焓扩散温偏 |

![二元 Stefan 管稳态质量分数剖面与解析解对比](../validation/figures/multispecies_stefan_profiles.svg)

**图5.15** 二元 Stefan 管稳态组分质量分数剖面与式（5.149c）解析解对比（160 单元相对 $L_2$ 误差 $3.42\times10^{-5}$，实测收敛阶 $2.025$）。

![不等扩散系数二元扩散零和修正通量剖面与解析解对比](../validation/figures/multispecies_correction_profiles.svg)

**图5.16** 不等扩散系数（$D_A/D_B=4$）二元扩散剖面与式（5.149e）隐式解析解对比（相对 $L_2$ 误差 $4.14\times10^{-5}$，实测收敛阶 $1.999$）。

![三组分瞬态扩散 BDF2 质量分数分布与误差函数解析解对比](../validation/figures/multispecies_diffusion_profiles.svg)

**图5.17** 三组分瞬态扩散在 $t=0.005\ \mathrm{s}$ 时的 BDF2 数值解与式（5.149d）误差函数解析解对比（相对 $L_2$ 误差 $2.28\times10^{-4}$，实测收敛阶 $2.027$）。

![三元 He-O2-N2 可压缩喷管轴向分布与准一维等熵解析解对比](../validation/figures/reacting_ms_nozzle_profiles.svg)

**图5.18** $\mathrm{He}\text{–}\mathrm{O_2}\text{–}\mathrm{N_2}$ 三元可压缩收缩喷管（$\gamma=1.448$）轴向压力、温度与马赫数分布与准一维多组分等熵解析解对比。

![不等比热对向扩散的组分焓扩散温度偏离与变密度 BVP 对比](../validation/figures/reacting_enthalpy_diff_profiles.svg)

**图5.19** 不等比热（$c_{p,A}=2000, c_{p,B}=1000\ \mathrm{J/(kg\cdot K)}$）零流速对向扩散温度与组分剖面：数值解精确再现式（5.144）焓扩散项引起的 $-29.35\ \mathrm{K}$ 中点温偏（温度 $L_2=4.14\times10^{-5}$）。

经典三元非 Fick 扩散实验可进一步采用 Duncan 和 Toor 的 H₂–N₂–CO₂ 双球实验（[NASA ADS 文献记录](https://ui.adsabs.harvard.edu/abs/1962AIChE...8...38D/abstract)），但必须先实现并验证 Maxwell–Stefan 矩阵通量，不能用当前独立 Fick 通量替代该实验的物理机制。

## 3.12 化学反应流

### 3.12.1 燃烧形式与控制方程

化学反应通过物质转化和能量释放或吸收，改变温度、组分、压力、密度及流动特性。典型燃烧形式包括：

- **层流燃烧**：火焰锋面较平滑，传播由分子扩散和化学动力学共同控制；
- **湍流燃烧**：湍流增强混合和传热传质，火焰褶皱，并可能局部熄灭和再点燃；
- **爆轰**：燃烧波以超音速传播，激波压缩与快速放热相互维持，压力峰值和网格要求远高于普通燃烧。

化学反应流的基本未知量仍是 $\mathbf V$、$p$、$T$ 和 $y_k$，控制方程为式（5.139）—（5.145）。关键在于计算化学源项 $\dot\omega_k$ 及相应能量源项，并处理流动、扩散和化学时间尺度之间的巨大差异。

### 3.12.2 总包反应、基元反应与 Arrhenius 定律

一个总包反应可表示为

$$
\mathrm F+a\,\mathrm{Ox}\rightarrow b\,\mathrm{Pr}.
$$

若反应速率 $q=k_G(T)[X_F]^n[X_{Ox}]^m$，则各摩尔浓度变化率为

$$
\frac{\mathrm d[X_F]}{\mathrm dt}=-q,
\qquad
\frac{\mathrm d[X_{Ox}]}{\mathrm dt}=-aq,
\qquad
\frac{\mathrm d[X_{Pr}]}{\mathrm dt}=bq.
\tag{5.150}
$$

总包反应是整体计量关系，不一定代表真实基元过程。基元反应则描述实际分子事件，燃烧中常见双分子反应。温度相关速率常数通常采用 Arrhenius 形式：

$$
k_f(T)=AT^b\exp\left(-\frac{E_A}{R_uT}\right).
\tag{5.151}
$$

指前因子 $A$、温度指数 $b$ 和活化能 $E_A$ 必须来自同一套反应机理，并注意浓度单位、压力单位和摩尔质量单位的一致性。

### 3.12.3 多步反应机理的源项

第 $i$ 个可逆基元反应写为

$$
\sum_{j=1}^N\nu_{ji}'X_j
\rightleftharpoons
\sum_{j=1}^N\nu_{ji}''X_j,
\qquad i=1,\ldots,L.
\tag{5.152}
$$

其反应进度率为

$$
q_i=k_{fi}\prod_{j=1}^N[X_j]^{\nu_{ji}'}
-k_{ri}\prod_{j=1}^N[X_j]^{\nu_{ji}''}.
\tag{5.153}
$$

组分 $j$ 的摩尔净生成率和质量净生成率分别为

$$
\dot\omega_{j,mol}=\sum_{i=1}^L\nu_{ji}q_i,
\qquad
\nu_{ji}=\nu_{ji}''-\nu_{ji}',
\qquad
\dot\omega_j=M_j\dot\omega_{j,mol}.
\tag{5.154}
$$

能量方程中的化学热源为

$$
S_{chem}=-\sum_{j=1}^Nh_{f,j}^0\dot\omega_j.
\tag{5.155}
$$

正、逆反应速率常数可以通过热力学平衡常数关联。详细机理中的快速可逆反应会造成显著刚性，通常需要隐式 ODE 积分、雅可比矩阵或适当的分裂方法，而不能简单使用过大的显式化学时间步。

**验证算例：可逆基元反应弛豫与零维定容自燃（`reversible_*`、`ignition_wd1_*`、`ignition_wd2`）**

- **算例描述**：
  1. **等温可逆基元弛豫（`reversible_coarse/medium/fine`）**：封闭反应器中 $A\rightleftharpoons B$（等摩尔质量 $0.028\ \mathrm{kg/mol}$、等温 $T=1000\ \mathrm{K}$、无反应热），正向 $A_f=500\ \mathrm{s}^{-1}$、逆向 $A_r=125\ \mathrm{s}^{-1}$、$E_a=20\ \mathrm{kJ/mol}$（平衡常数 $K_{\mathrm{eq}}=4$、精确平衡态 $Y_{A,\mathrm{eq}}=0.2$），初值 $Y_A(0)=0.9$，采用 BDF2 步长 $\Delta t=4, 2, 1\ \mathrm{ms}$ 推进至 $t=0.04\ \mathrm{s}$。
  2. **$\mathrm{CH_4}$–空气定容绝热自燃（`ignition_wd1_total/sensible` 与 `ignition_wd2`）**：绝热封闭定容反应器初始充入化学计量比甲烷—空气混气（$T_0=1150\ \mathrm{K}$、$p_0=101325\ \mathrm{Pa}$），分别采用 Westbrook–Dryer 单步机理（$\mathrm{CH_4}+2\mathrm{O_2}\to\mathrm{CO_2}+2\mathrm{H_2O}$，反应级数 $0.2/1.3$，同时对比 `total_enthalpy` 与 `sensible_enthalpy` 两种能量方程形式）及两步含可逆 $\mathrm{CO}+\frac12\mathrm{O_2}\rightleftharpoons\mathrm{CO_2}$ 机理，启用自适应 RK2 刚性化学 ODE 算子分裂（$\Delta t=0.1\ \mathrm{ms}$ 推进至 $12\text{–}15\ \mathrm{ms}$），对照独立高精度自适应 ODE 参考解。
- **结果与分析**：等温可逆反应三套时间步的 $Y_A$ 终态误差单调衰减为 **$5.57\times10^{-5}\to 2.94\times10^{-6}\to 9.58\times10^{-7}$**，准确趋近平衡态 $0.2$。如图5.20所示，在剧烈热失控自燃中，单步机理精确捕捉了毫秒级点火延迟与 $3631.1\ \mathrm{K}$ 绝热温升（全过程相对 ODE 参考解最大温度误差仅 **$2.23\times10^{-5}$**），且总焓（式 5.144）与显焓（式 5.155）两种离散形式的差值仅 **$1.28\times10^{-7}$**，严密验证了两种能量方程的数学等价性；两步机理中中间产物 $\mathrm{CO}$ 先骤升后氧化并在高温下与 $\mathrm{CO_2}$ 达成吸热离解平衡，将终态温度物理合理地压低至 $3313.6\ \mathrm{K}$（相对 ODE 误差 **$5.85\times10^{-5}$**，碳元素质量守恒误差 **$1.43\times10^{-7}$**）。

![甲烷-空气单步与两步 Westbrook-Dryer 零维定容绝热自燃曲线](../validation/figures/reacting_ignition_wd_profiles.svg)

**图5.20** 化学计量比 $\mathrm{CH_4}$–空气定容绝热自燃温度与组分历程（Westbrook–Dryer 单步与两步可逆 $\mathrm{CO}\rightleftharpoons\mathrm{CO_2}$ 机理，数值解与独立自适应 RK2 参考解吻合至 $10^{-5}$ 量级）。

### 3.12.4 层流火焰与 Damköhler 数

层流火焰厚度通常很小，传播速度受压力、温度、混合物组成和反应动力学影响。流动与化学时间尺度之比用 Damköhler 数表示：

$$
Da=\frac{\tau_{flow}}{\tau_{chem}},
\qquad
\tau_{flow}=\frac{\ell_0}{v_m'},
\qquad
\tau_{chem}=\frac{\delta_L}{S_L},
\tag{5.156}
$$

其中 $S_L$ 和 $\delta_L$ 分别为层流火焰速度和厚度。

- $Da\gg1$：化学反应相对流动很快，反应区可在局部快速完成；
- $Da\ll1$：化学反应较慢，组分和温度可在反应前经历较长输运过程；
- $Da\sim1$：流动混合与化学反应均不可忽略，需要同时考虑两者。

预混和非预混是燃料与氧化剂初始混合状态的分类，不能仅凭 $Da$ 的大小定义。非预混燃烧通常更受混合控制，而预混火焰传播对化学动力学和火焰结构十分敏感。

**验证算例：层流扩散火焰与一维可压缩预混火焰（`burke_schumann`、`ch4_laminar_flame`、`premixed_1d`）**

1. **二维平面 Burke–Schumann 层流扩散火焰（`burke_schumann`）**
   - **算例描述**：对称半槽道同轴平行进气，内侧燃料入口（$Y_F=0.2, Y_{\mathrm{N_2}}=0.8$）与外侧氧化剂入口（$Y_O=0.2, Y_{\mathrm{N_2}}=0.8$）均以 $U=0.5\ \mathrm{m/s}, T=300\ \mathrm{K}$ 进入，令 $M_k=0.028$、$c_p=1000$、$D=5\times10^{-5}\ \mathrm{m^2/s}$ 且 $\lambda=\rho c_p D$（严格单位 Lewis 数 $Le=1$），施加快速不可逆反应 $F+O\to 2P$（$A=5\times10^3, E_a=0$，弱放热以保持近常物性），直接对照经典 Burke–Schumann 二维傅里叶级数解析火焰面与温度分布。
   - **结果与分析**：如图5.21所示，数值解清晰再现了从入口交界处向对称轴闭合的无限快反应火焰面轮廓，守恒标量混合分数 $Z$ 的全场相对 $L_2$ 误差为 **$0.816\%$**，温升 $\Delta T$ 的相对 $L_2$ 误差为 **$1.172\%$**，质量不平衡为 $1.00\times10^{-17}$。

![二维 Burke–Schumann 扩散火焰温度与产物云图及解析火焰面](../validation/figures/reacting_burke_schumann_contour.svg)

**图5.21** 二维平面 Burke–Schumann 层流扩散火焰温度、产物云图与解析火焰面位置对比（混合分数 $Z$ 相对 $L_2=0.816\%$，温升 $L_2=1.172\%$）。

2. **二维强放热可压缩 $\mathrm{CH_4}$–空气层流同轴扩散火焰（`ch4_laminar_flame`）**
   - **算例描述**：与上例同构的二维同轴扩散流道，燃料入口 $Y_{\mathrm{CH_4}}=0.25, Y_{\mathrm{N_2}}=0.75$、空气入口 $Y_{\mathrm{O_2}}=0.233, Y_{\mathrm{N_2}}=0.767$，入口温度 $500\ \mathrm{K}$、速度 $0.25\ \mathrm{m/s}$，采用单步有限速率甲烷氧化机理（$A=5\times10^7, E_a=70\ \mathrm{kJ/mol}$）与完整可压缩理想气体状态方程。
   - **结果与分析**：如图5.22所示，强放热反应在化学计量混合面形成高温扩散火焰锋（$T_{\max}=1603.8\ \mathrm{K}$），高温引起气体密度剧烈下降 $3.41$ 倍，连续性约束驱动热膨胀流场加速 $2.73$ 倍（$U_{\max}=0.682\ \mathrm{m/s}$），全过程温度—混合分数散点严格受 Bilger 平衡片包络约束，单元质量不平衡为 $6.10\times10^{-18}$。

![二维强放热可压缩 CH4-空气层流同轴扩散火焰云图](../validation/figures/reacting_ch4_laminar_contour.svg)

**图5.22** 二维可压缩强放热 $\mathrm{CH_4}$–空气层流同轴扩散火焰温度、密度与速度场云图（$T_{\max}=1603.8\ \mathrm{K}$，热膨胀加速 $2.73$ 倍）。

3. **一维燃烧器稳定贫燃 $\mathrm{CH_4}$–空气可压缩预混火焰（`premixed_1d`）**
   - **算例描述**：当量比 $\phi=0.7$ 的贫燃甲烷—空气预混气以 $U_u=0.35\ \mathrm{m/s}, T_u=400\ \mathrm{K}, p=101325\ \mathrm{Pa}$ 进入一维绝热通道，采用有限速率机理（$A=4.5\times10^7, E_a=95\ \mathrm{kJ/mol}$）与 Venkatakrishnan 限制器求解稳态预混火焰结构，对照独立 300 单元高精度一维 BVP 参考解。
   - **结果与分析**：如图5.23所示，在薄预热区与反应区内，传热与组分扩散向上游传播并与来流平衡，形成稳定的自持预混火焰锋面；燃后平衡温度达 $1740.9\ \mathrm{K}$（对比参考解 $1762.5\ \mathrm{K}$，相对误差 **$1.22\%$**），由质量通量守恒 $\rho_u U_u=\rho_b U_b$ 决定的热膨胀速度比 $U_b/U_u=4.352$（参考 $4.406$，误差 $1.2\%$），质量不平衡低至 $5.42\times10^{-20}$。

![一维可压缩层流预混 CH4–空气火焰剖面与独立 BVP 参考解对比](../validation/figures/reacting_premixed_1d_profiles.svg)

**图5.23** 一维可压缩贫燃 $\mathrm{CH_4}$–空气层流预混火焰（$\phi=0.7$）温度、组分与热膨胀加速剖面与独立 300 单元 BVP 参考解对比。

### 3.12.5 湍流燃烧模式与有限速率模型

根据火焰厚度、积分尺度 $\ell_0$ 和 Kolmogorov 尺度 $\ell_K$，可初步区分：

| 模式 | 典型判据 | 主要特征 |
|---|---|---|
| 褶皱层流火焰 | $Da>1$，$\delta_L\ll\ell_K$ | 反应区薄，湍流主要使火焰面褶皱 |
| 旋涡小火焰 | $Da\sim1$，$\ell_0>\delta_L>\ell_K$ | 小火焰结构与涡相互作用，反应区增厚 |
| 分布反应 | $Da<1$，$\delta_L>\ell_0$ | 反应时间超过主要涡时间尺度，反应分布更分散 |

**有限速率模型**直接使用式（5.153）和式（5.154）计算化学源项。它适合层流、复杂有限速率化学以及需要保留不同化学时间尺度的问题。在湍流中直接对平均组分和平均温度代入 Arrhenius 公式，会忽略脉动与强非线性化学之间的耦合，通常需要额外的湍流—化学相互作用模型。

### 3.12.6 涡耗散模型

涡耗散模型（EDM）假设化学反应足够快，速率由湍流混合控制，从而避免直接计算 Arrhenius 动力学。对反应 $r$，其速率幅值可概括为

$$
\mathcal R_r=A\rho\frac{\varepsilon}{k}
\min\left\{
\min_{\mathcal R}\left[
\frac{Y_{\mathcal R}}{\nu_{\mathcal R,r}'M_{\mathcal R}}
\right],
B\frac{\sum_{\mathcal P}Y_{\mathcal P}}
{\sum_{\mathcal P}\nu_{\mathcal P,r}''M_{\mathcal P}}
\right\},
\tag{5.157}
$$

组分质量源项由 $(\nu_{i,r}''-\nu_{i,r}')M_i\mathcal R_r$ 计算。反应物项限制燃烧不能越过缺乏反应物的区域，产物项可用于避免未混合区域过早反应。模型常数 $A$、$B$ 按具体实现选取。

EDM 成本低，适合快速湍流非预混燃烧和单步或两步总包机理。由于各反应共享湍流混合速率，它不适合需要区分多种化学时间尺度的详细机理。LES 中可将混合时间尺度改为亚格子尺度估计，例如

$$
\tau_{sgs}^{-1}=\sqrt{2S_{ij}S_{ij}},
\qquad
S_{ij}=\frac12\left(\frac{\partial u_i}{\partial x_j}
+\frac{\partial u_j}{\partial x_i}\right).
\tag{5.158}
$$

### 3.12.7 涡耗散概念模型

涡耗散概念模型（EDC）同时考虑湍流混合和有限速率化学，特别适合 $Da\sim1$ 的情形。其基本假设为：

1. 化学反应发生在占单元体积一小部分的精细结构中；
2. 精细结构可视为恒压反应器，以单元当前组分和温度为初值；
3. 在精细尺度时间 $\tau^*$ 内用 ODE 求解器积分化学动力学，得到 $Y_i^*$。

组分源项写为

$$
R_i=\rho\kappa\frac{Y_i^*-Y_i}{\tau^*},
\tag{5.159}
$$

其中 $\kappa$ 为精细结构体积分数。经典尺度估计为

$$
\kappa=\frac{\xi^{*2}}{1-\xi^{*2}},
\qquad
\xi^*=C_\xi\left(\frac{\nu\varepsilon}{k^2}\right)^{1/4},
\qquad
\tau^*=C_\tau\left(\frac{\nu}{\varepsilon}\right)^{1/2},
\tag{5.160}
$$

Magnussen 原始 EDC 模型常取 $C_\xi=2.1377$、$C_\tau=0.4082$。实际实现还需限制 $\kappa$ 和 $\tau^*$ 的数值范围，并保证与化学积分时间一致。

部分平均搅拌反应器（PaSR）形式的 EDC 可使用

$$
\kappa=\frac{t_c}{t_c+t_{mix}}=\frac1{1+Da},
\qquad
Da=\frac{t_{mix}}{t_c},
\qquad
\tau^*=\min(t_c,t_{mix}),
\tag{5.161}
$$

其中 $t_c$ 由局部有限速率化学估计，$t_{mix}$ 由湍流时间尺度估计。与标准 EDC 相比，PaSR 通过化学与混合时间直接调节反应体积分数和积分时间，但模型定义不能混用。

**验证算例：湍流预混燃烧室与湍流非预混射流扩散火焰（`moreau_*` 与 `turbulent_jet_*`）**

1. **Moreau (1977) ONERA 二维平面湍流预混燃烧室（`moreau_cold` / `keps_edm` / `sst_edm` / `keps_fred`）**
   - **算例描述**：经典 ONERA 平面燃烧室基准：上方高速主预混气流（$\phi=0.8$ $\mathrm{CH_4}$–空气，$U=65\ \mathrm{m/s}, T=600\ \mathrm{K}$）与下方高温已燃引燃流（$U=130\ \mathrm{m/s}, T=2000\ \mathrm{K}$）平行进入矩形绝热燃烧室，入口湍流强度 $I=5\%$，湍流普朗特数 $Pr_t=0.85$、施密特数 $Sc_t=0.7$。对比四组工况：无反应惰性混合（`cold`）、标准 $k$–$\varepsilon$+EDM（$A=4.0, B=0.5$）、SST-2003+EDM 与标准 $k$–$\varepsilon$+FR/ED（有限速率与 EDM 取小值）。
   - **结果与分析**：如图5.24—5.25所示，高速引燃流与冷主气流的剪切层中产生强湍流脉动，激发斜向扩展的湍流预混火焰锋面（火焰厚度向下游横向扩展至 $35\text{–}42\ \mathrm{mm}$）。强放热膨胀使下游最大轴向速度由惰性工况的 $132.17\ \mathrm{m/s}$ 显著加速至 $158.48\ \mathrm{m/s}$（$k$–$\varepsilon$+EDM，$T_{\max}=2138.7\ \mathrm{K}$）、$151.62\ \mathrm{m/s}$（SST+EDM，$T_{\max}=2069.6\ \mathrm{K}$）和 $146.67\ \mathrm{m/s}$（$k$–$\varepsilon$+FR/ED，$T_{\max}=2108.1\ \mathrm{K}$）。对比纯 EDM 与 FR/ED 可清晰看到湍流—化学耦合差异：纯 EDM 只要存在反应物与产物就会立即以 $\varepsilon/k$ 速率放热，导致引燃剪切层上游温度抬升偏早；而 FR/ED 在冷侧受 Arrhenius 活化能限制，正确再现了实验观测到的上游点火延迟与较缓的初期火焰张角。

![Moreau (1977) 湍流预混燃烧室流场云图（可压缩 k-epsilon + EDM）](../validation/figures/reacting_moreau_contour.svg)

**图5.24** Moreau (1977) 二维湍流预混燃烧室可压缩 $k$–$\varepsilon$ + EDM 燃烧云图，清晰呈现高温引燃流下游斜向扩展的湍流火焰锋面与热膨胀加速。

![Moreau (1977) 湍流预混燃烧室不同湍流与燃烧模型截面温度与速度对比](../validation/figures/reacting_moreau_profiles.svg)

**图5.25** Moreau (1977) 燃烧室下游截面温度与速度分布对比（惰性流动、$k$–$\varepsilon$+EDM、SST+EDM 与 $k$–$\varepsilon$+FR/ED，FR/ED 准确体现冷侧化学动力学点火延迟）。

2. **二维平面湍流非预混 $\mathrm{CH_4}$–空气同轴射流扩散火焰（`turbulent_jet_keps_edm` 与 `turbulent_jet_keps_edc`）**
   - **算例描述**：冷态燃料射流（$U=24\ \mathrm{m/s}, T=300\ \mathrm{K}, Y_{\mathrm{CH_4}}=0.25, Y_{\mathrm{N_2}}=0.75, I=8\%$）与外侧同向冷空气（$U=12\ \mathrm{m/s}, T=300\ \mathrm{K}, Y_{\mathrm{O_2}}=0.233, I=5\%$）形成湍流剪切扩散火焰，采用变密度可压缩 $k$–$\varepsilon$ 分别耦合纯混合控制的 EDM（式 5.157）与包含精细结构恒压 ODE 积分的 EDC（式 5.159—5.160，配 `venkatakrishnan` 光滑限制器消除小浓度下冲）。
   - **结果与分析**：如图5.26所示，两种模型均在 $4026\text{–}4110$ 步内稳定收敛至机器级守恒（$\max|\sum y_k-1|=0$、质量不平衡 $\le 1.63\times10^{-16}$），峰值速度因热膨胀均由 $24\ \mathrm{m/s}$ 加速至 $41.6\text{–}41.7\ \mathrm{m/s}$。EDM 预测峰值温度 $1685.1\ \mathrm{K}$，而 EDC 通过精细尺度反应区时间 $\tau^*$ 内的有限速率 ODE 积分给出更集中的反应区与更高峰值温度 $1924.5\ \mathrm{K}$——两者均严格位于该进气组分对应的绝热化学平衡片峰值 $T_{\mathrm{eq}}(Z_{\mathrm{st}})=2059.2\ \mathrm{K}$ 之下，直观展现了 $Da\sim 1$ 条件下精细结构动力学与湍流混合的共同调控作用。

![二维湍流非预混 CH4–空气射流火焰 EDM 与 EDC 云图对比](../validation/figures/reacting_turbulent_jet_contour.svg)

**图5.26** 二维平面湍流非预混 $\mathrm{CH_4}$–空气射流扩散火焰 EDM 与 EDC 模型温度场云图对比（峰值温度 $1685.1\ \mathrm{K}$ 与 $1924.5\ \mathrm{K}$ 均严格受绝热化学平衡片 $T_{\mathrm{eq}}(Z_{\mathrm{st}})=2059.2\ \mathrm{K}$ 约束）。

### 3.12.8 爆燃转爆轰与数值要求

爆燃转爆轰（DDT）涉及强间断、非线性放热和激波—化学耦合。主要困难包括：

- 激波、接触间断和反应区需要高分辨率捕捉；
- 爆轰胞格和诱导区尺度很小，网格不足会改变传播速度甚至误判是否起爆；
- Arrhenius 速率对温度高度敏感，数值误差会被非线性放大；
- 三维大规模计算需要并行和自适应加密。

一种简化的诱导变量 $\delta$ 模型可写为

$$
\frac{\partial\rho\delta}{\partial t}
+\frac{\partial\rho\delta u_j}{\partial x_j}
=-k_\delta\rho\exp\left(-\frac{E_\delta}{RT}\right),
\tag{5.162}
$$

用于描述诱导过程的消耗。实际 DDT 计算通常需要守恒型可压缩 Euler 或 Navier–Stokes 求解器、高分辨率界面通量、合适的激波限制器、严格时间步控制和 AMR。普通不可压缩 SIMPLE 压力修正框架不能直接处理强激波和超音速爆轰波。

### 3.12.9 化学反应流的综合求解与验证

一个含化学反应的时间步可组织为：

1. 求解连续性和动量方程，获得满足质量约束的速度与压力；
2. 用所选有限速率、EDM、EDC 或 PaSR 模型计算化学反应源项及其线性化系数；
3. 将化学源项耦合入组分对流—扩散方程并求解各组分质量分数；
4. 求解包含化学热（或隐含生成焓）与组分焓扩散的能量方程；
5. 更新密度、温度相关物性、湍流量和扩散系数；
6. 重复外迭代，直至组分、温度、压力和反应速率稳定。

验证时应检查：

- 元素守恒、总质量守恒和能量守恒；
- $0\leq y_k\leq1$ 及 $\sum_ky_k=1$；
- 化学积分误差、时间步和网格敏感性；
- 层流火焰速度、点火延迟、火焰厚度或实验温度剖面；
- 湍流模型与燃烧模型的适用范围是否一致。

喷管两步煤油燃烧等算例可联合使用 PIMPLE、$k$–$\varepsilon$、总焓、组分输运和 EDM，但模型组合能够运行并不等于化学预测已经得到验证。最终仍需与实验或更高保真度结果比较。

### 3.12.10 本项目的可压缩多组分与化学反应实现及验证

本项目在 `src/flow/ChemistryModel.*`、`MultiSpeciesModel.*`、`EnergyModel.*`、`TurbulenceModel.*`、`SimpleSolver.*` 和 `src/material/IdealGasMixture.*` 中完成了式（5.143）—（5.161）对应的可压缩多组分与化学反应燃烧求解器，主要包含以下建模与数值处理要点：

1. **能量方程的两种等价格式与守恒焓扩散**：`EnergyModel` 支持 `energy_formulation = total_enthalpy`（默认，式 5.144，不含显式 $S_{chem}$）与 `sensible_enthalpy`（式 5.155，显式添加 $S_{chem}=-\sum_k h_{f,k}^0\dot\omega_k$）。两种格式均在内部面上直接使用 `MultiSpeciesModel` 存储的零和扩散通量 $J_{k,f}$ 构造守恒面通量 $\sum_k h_{k,f}(J_{k,f}+\Gamma_{H,eff,f}\nabla y_k\cdot\mathbf A_f)$，并借助 `IdealGasMixture::temperatureFromEnthalpy` 由牛顿迭代反演静温 $T$。
2. **多步动力学与湍流燃烧封闭**：`ChemistryModel` 实现了 `finite_rate`（总包非计量反应级数、基元可逆反应及三体增强因子）、`edm`（式 5.157）、`finite_rate_edm`（局部取 Arrhenius 与 EDM 速率较小值）、`edc`（式 5.159—5.160）及 `pasr`（式 5.161），并在读入反应机理时自动校验每条反应的质量计量守恒 $\sum_k(\nu_{kj}''-\nu_{kj}')M_k=0$。对 $k$–$\varepsilon$ 模型取混合频率 $\omega_{mix}=\varepsilon/k$，对 SST $k$–$\omega$ 模型取 $\omega_{mix}=\beta^*\omega$。
3. **分离式 SIMPLE 中的刚性源项线性化与算子分裂**：
   - 稳态及中等刚性问题采用 Patankar 保正线性化 $\dot\omega_k \approx S_k^+ - d_k y_k$（$S_k^+\ge0$，$d_k\ge0$）。对消耗项取 $d_k=\max(\dot\omega_k^-/y_k, -\partial\dot\omega_k/\partial y_k)$；对快速反应（$Da\gg1$）中的生成组分引入保持精确不动点的过冲保护对角项 $d_k^+ = \dot\omega_k^+/0.1$（同时将 $d_k^+ y_k^*$ 移入右端），既阻止迭代初期生成物质量分数越过 1，又避免将痕量反应物（如 $y_{\mathrm{CH}_4}\sim10^{-12}$）高达 $10^{10}$ 的 $1/y$ 对角刚度错误施加到产物方程导致假收敛。
   - 瞬态强刚性热失控（如零维自燃）以及 EDC/PaSR 精细结构反应器采用自适应步长的二阶中点（RK2）本地绝热反应器积分（`chemistry_ode = true`，支持定容与定压模式），在保证元素守恒和正定性的同时精确捕捉微秒级点火跃变。

为系统检验从纯可压缩多组分流动到湍流燃烧的各层物理机制，项目建立了包含 10 个基准算例族、共 17 组计算的自动化验证集（`make validate-reacting`，全部 17/17 通过，详细指标记录于 `validation/reacting_metrics.csv`）。各算例的详细配置与物理分析已嵌入前述对应章节，汇总索引如下：

| 验证算例族（算例数） | 对应章节与图表 | 检验的核心物理与模型 | 关键定量验证指标（$\max|\sum y_k-1|=0$） |
|---|---|---|---|
| `ms_nozzle` / `enthalpy_diffusion`（2） | 第3.11.9节（图5.18—5.19） | 三元可压缩等熵流与不等比热焓扩散项 | 喷管 $p\ L_2=1.08\%$；焓扩散温偏 $-29.35\ \mathrm{K}$，$T\ L_2=4.14\times10^{-5}$ |
| `reversible_*` / `ignition_wd1_*` / `ignition_wd2`（6） | 第3.12.3节（图5.20） | 可逆基元平衡、总焓/显焓等价性与刚性自燃 ODE | BDF2 误差降至 $9.58\times10^{-7}$；自燃误差 $\le 5.85\times10^{-5}$；总/显焓差 $1.28\times10^{-7}$ |
| `burke_schumann` / `ch4_laminar_flame` / `premixed_1d`（3） | 第3.12.4节（图5.21—5.23） | 平面层流扩散火焰、强放热膨胀与一维预混火焰 | $Z\ L_2=0.816\%$；$\mathrm{CH_4}$ 热膨胀加速 $2.73\times$；预混燃温误差 $1.22\%$ |
| `moreau_*` / `turbulent_jet_*`（6） | 第3.12.7节（图5.24—5.26） | 湍流预混（EDM/SST/FR-ED）与非预混射流（EDM/EDC） | Moreau 火焰展宽 $35\text{–}42\ \mathrm{mm}$；射流 EDM $1685.1\ \mathrm{K}$ / EDC $1924.5\ \mathrm{K}$ |

需要指出的是，当前模型采用常值或线性 $c_{p,k}(T)$、混合物平均 Fick 扩散与二维 RANS 压力基可压缩 SIMPLE 框架，尚未包含 7 系数 NASA 热力学多项式、热辐射、完整 Maxwell–Stefan 扩散或适用于强激波/爆轰（DDT）的密度基激波捕捉格式；在高温单步总包机理下由于缺少自由基离解，绝热火焰温度高于真实详细机理值，使用时应遵循第3.12.8节所述的适用边界。

## 本章小结

多相流模型的选择首先取决于界面尺度和相间运动。VOF 通过体积分数输运和界面重构解析自由表面，CICSAM 属于代数压缩格式，PLIC 属于几何重构。ASM 用漂移速度补充混合物模型，Euler–Euler 分别求解各相方程并用阻力、升力、虚拟质量力和传质耦合，Euler–Lagrange 则追踪颗粒轨迹并把交换量反馈给连续相。

多组分流动以共享混合物速度和扩散通量为基础。组分方程必须满足质量分数归一、扩散通量总和为零和元素守恒。可压缩多组分能量方程还需包含组分扩散携带的焓及生成焓对应的化学能源；总焓格式（无独立 $S_{chem}$）与显焓格式（含 $S_{chem}=-\sum_k h_{f,k}^0\dot\omega_k$）在热力学和离散层面必须严格成套一致。

化学反应源项可由总包或基元机理、Arrhenius 定律和多步反应网络计算。有限速率模型保留化学动力学，EDM 以湍流混合控制快速反应，FR/ED 与 EDC/PaSR 则通过动力学—混合最小速率或局部精细结构反应器处理有限 Damköhler 数效应。通过结合 Patankar 保正线性化、过冲保护和刚性 ODE 算子分裂，本项目已在压力基可压缩 SIMPLE 求解器中完成多组分可压缩流动、变物性 RANS 湍流与层流/湍流燃烧模型的耦合实现，并通过了 17 组解析、ODE/BVP 及经典文献算例验证。DDT 还涉及强激波和反应区耦合，需要高分辨率可压缩算法和 AMR，不能简单套用亚声速 SIMPLE 框架。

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
13. 对所有组分方程求和，证明 $\sum_k\mathbf j_k=0$ 和 $\sum_k\dot\omega_k=0$ 的必要性。
14. 推导理想气体混合物的 $R_{mix}=R_u\sum_ky_k/M_k$，并说明质量分数和摩尔分数如何转换。
15. 解释多组分总焓方程中 $-\nabla\cdot\sum_kh_k\mathbf j_k$ 的物理意义。
16. 对反应 $\mathrm F+a\mathrm{Ox}\rightarrow b\mathrm{Pr}$，验证各组分的质量生成率满足总质量守恒，并写出相应元素守恒条件。
17. 为什么 Arrhenius 源项不能直接对平均温度求值后就代表湍流平均反应速率？
18. 比较有限速率、EDM 和 EDC 对化学时间尺度与湍流时间尺度的处理。
19. 分析 $Da\gg1$、$Da\sim1$ 和 $Da\ll1$ 时数值求解中应重点关注的误差来源。
20. 说明强爆轰计算为什么需要高分辨率守恒格式和 AMR，以及仅加密网格为何仍不足以保证正确起爆。

## 延伸阅读

1. Hirt, C. W., and Nichols, B. D. Volume of fluid (VOF) method for the dynamics of free boundaries. *Journal of Computational Physics*, 1981, 39: 201–225.
2. Brackbill, J. U., Kothe, D. B., and Zemach, C. A continuum method for modeling surface tension. *Journal of Computational Physics*, 1992, 100: 335–354.
3. Ubbink, O., and Issa, R. I. A method for capturing sharp fluid interfaces on arbitrary meshes. *Journal of Computational Physics*, 1999, 153: 26–50.
4. Crowe, C. T., Schwarzkopf, J. D., Sommerfeld, M., and Tsuji, Y. *Multiphase Flows with Droplets and Particles*. 2nd ed., CRC Press, 2012.
5. Bird, R. B., Stewart, W. E., and Lightfoot, E. N. *Transport Phenomena*. 2nd ed., Wiley, 2002.
6. Kee, R. J., Coltrin, M. E., and Glarborg, P. *Chemically Reacting Flow: Theory and Practice*. Wiley, 2003.
7. Poinsot, T., and Veynante, D. *Theoretical and Numerical Combustion*. 3rd ed., 2011.
8. Peters, N. *Turbulent Combustion*. Cambridge University Press, 2000.
9. Wilke, C. R. A viscosity equation for gas mixtures. *Journal of Chemical Physics*, 1950, 18: 517–519. [DOI: 10.1063/1.1747673](https://doi.org/10.1063/1.1747673).
10. Taylor, R., and Krishna, R. *Multicomponent Mass Transfer*. Wiley, 1993.
11. Duncan, J. B., and Toor, H. L. An experimental study of three component gas diffusion. *AIChE Journal*, 1962, 8: 38–41. [NASA ADS record](https://ui.adsabs.harvard.edu/abs/1962AIChE...8...38D/abstract).
12. Crank, J. *The Mathematics of Diffusion*. 2nd ed., Oxford University Press, 1975.
13. Krishna, R., and Wesselingh, J. A. The Maxwell–Stefan approach to mass transfer. *Chemical Engineering Science*, 1997, 52: 861–911.
14. [COMSOL Application Library: Stefan Tube](https://doc.comsol.com/6.1/doc/com.comsol.help.models.chem.stefan_tube/stefan_tube.html). 包含三元 Stefan 管的模型方程、二元扩散系数和实验对比设置。
15. Burke, S. P., and Schumann, T. E. W. Diffusion flames. *Industrial & Engineering Chemistry*, 1928, 20(10): 998–1004.
16. Magnussen, B. F., and Hjertager, B. H. On mathematical modeling of turbulent combustion with special emphasis on soot formation and combustion. *Symposium (International) on Combustion*, 1977, 16(1): 719–729.
17. Moreau, P. Turbulent flame development in a high velocity premixed flow. *AIAA Paper* 77-49, 1977.
18. Westbrook, C. K., and Dryer, F. L. Simplified reaction mechanisms for the oxidation of hydrocarbon fuels in flames. *Combustion Science and Technology*, 1981, 27(1–2): 31–43.
19. Magnussen, B. F. On the structure of turbulence and a generalized eddy dissipation concept for chemical reaction in turbulent flow. *AIAA Paper* 81-0042, 1981.
