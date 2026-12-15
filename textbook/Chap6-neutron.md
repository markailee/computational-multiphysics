# 第6章 中子输运与扩散方程的数值求解

中子输运计算的目标是求得中子角通量及其积分量，并进一步确定有效增殖因数、反应率、功率分布、泄漏和动力学参数。与第2章的流体标量输运相比，中子输运多了**飞行方向**这一独立变量；散射和裂变又把不同方向、不同能量群耦合起来。因此，一个完整算法必须同时处理时间、空间、方向、能量和本征值五个层面。

本章按“先建立方程，再逐层离散，最后求解与检验”的顺序展开：

| 节 | 内容 | 回答的问题 |
|---|---|---|
| 6.1 | 守恒方程与常用近似 | 解什么方程？多群 $S_N$ 与扩散近似从何而来？ |
| 6.2 | 有限体积空间离散 | 控制体积分如何一步步变成代数系数？ |
| 6.3 | 时间积分与缓发先驱核 | 瞬态如何推进？先驱核如何消元？ |
| 6.4 | 边界条件与材料界面 | 真空、反射、返照、入射如何进入矩阵？ |
| 6.5 | 源项、线性系统与 $k_{\mathrm{eff}}$ 迭代 | 散射源、裂变源如何组装和迭代？ |
| 6.6 | 稳定性、正性与迭代收敛 | 什么情况下出负值、振荡或收敛缓慢？ |
| 6.7 | 物理量与守恒校验 | 如何由通量得到功率、反应性和动力学参数？ |
| 6.8—6.9 | 验证算例与实施流程 | 如何确认结果可信？ |

重点推导单元中心有限体积法，同时说明其与有限差分法（FDM）和有限元法（FEM）的对应关系。验证部分讨论 Reed、IAEA、Takeda、TWIGL、LRA、Kobayashi 和 C5G7 等经典数值算例。公式编号接续第5章；形如“图6.2-1”的图是推导示意图，图5.51—5.62是本项目的验证结果图。

本章用 $\psi$ 表示角通量，$\phi$ 表示标量通量，$\mathbf J$ 表示净中子流密度；用 $v$ 表示中子速率，用 $\Sigma$ 表示宏观截面，用 $D$ 表示扩散系数。符号 $\mathsf A$ 和 $\mathsf F$ 分别表示离散后的非裂变算子和裂变算子，粗体 $\boldsymbol\Phi$ 或 $\boldsymbol\Psi$ 表示全部离散未知量。除特别说明外，界面外法向均由当前单元指向外部。

## 6.1 中子输运控制方程与常用近似

### 6.1.1 角通量、标量通量和中子流

设 $\psi(\mathbf r,E,\boldsymbol\Omega,t)$ 为位置 $\mathbf r$、能量 $E$、飞行方向 $\boldsymbol\Omega$ 和时间 $t$ 的中子角通量。若采用“每单位能量、每单位立体角”的定义，其量纲可写为

$$
[\psi]=\mathrm{cm^{-2}\,s^{-1}\,energy^{-1}\,sr^{-1}}.
$$

方向积分得到标量通量和净中子流密度：

$$
\boxed{
\phi(\mathbf r,E,t)=\int_{4\pi}\psi\,\mathrm d\Omega,
\qquad
\mathbf J(\mathbf r,E,t)=\int_{4\pi}\boldsymbol\Omega\psi\,\mathrm d\Omega
}.
\tag{5.268}
$$

标量通量可以理解为单位时间内穿过以该点为中心的小球的所有中子轨迹长度密度；它不是某个特定表面上的单向计数。穿过分界面的净流动由 $\mathbf J\cdot\mathbf n$ 给出，而反应率由相应截面与标量通量的乘积给出。角通量与角密度 $n_\psi$ 的关系是 $\psi=v n_\psi$；使用其他通量定义时，必须同步调整源项、角度权重和量纲。

宏观截面 $\Sigma_x$ 的单位通常为 $\mathrm{cm^{-1}}$，表示中子在单位飞行距离内发生反应 $x$ 的概率。$\Sigma_t$、$\Sigma_a$、$\Sigma_s$ 和 $\Sigma_f$ 分别表示总、吸收、散射和裂变截面。通常 $\Sigma_a$ 包含裂变消失道；$\nu\Sigma_f$ 才表示每次裂变平均产生的中子数所对应的产生截面。

### 6.1.2 一般时间相关 Boltzmann 输运方程

在线性、静止介质且核数据不随中子通量本身改变的条件下，一般中子输运方程写为

$$
\boxed{
\begin{aligned}
&\frac1{v(E)}\frac{\partial\psi}{\partial t}
+\boldsymbol\Omega\cdot\nabla\psi
+\Sigma_t(\mathbf r,E)\psi\\
&\quad=
\int_0^\infty\!\!\int_{4\pi}
\Sigma_s(\mathbf r,E'\!\to E,\boldsymbol\Omega'\!\to\boldsymbol\Omega)
\psi(\mathbf r,E',\boldsymbol\Omega',t)
\,\mathrm d\Omega'\,\mathrm dE'\\
&\qquad+
\frac{\chi_p(E)}{4\pi}
\int_0^\infty \nu_p(E')\Sigma_f(\mathbf r,E')
\phi(\mathbf r,E',t)\,\mathrm dE'\\
&\qquad+
\frac1{4\pi}\sum_{i=1}^{I}\chi_{d,i}(E)\lambda_i C_i(\mathbf r,t)
+Q(\mathbf r,E,\boldsymbol\Omega,t).
\end{aligned}}
\tag{5.269}
$$

这是一个关于相空间小体积 $\mathrm dV\,\mathrm dE\,\mathrm d\Omega$ 内中子数的收支方程。式中所有带撇量 $(E',\boldsymbol\Omega')$ 都表示**碰撞前**状态，不带撇量 $(E,\boldsymbol\Omega)$ 表示所考察的**碰撞后或当前**状态。各项可逐项理解如下。

1. **时间存储项 $v^{-1}\partial\psi/\partial t$**：由于 $\psi=v n_\psi$，它就等于角密度的时间变化率 $\partial n_\psi/\partial t$。系数 $1/v$ 把“通量随时间的变化”转换成“中子数密度随时间的变化”；$v(E)$ 是与能量对应的中子速率，不是介质速度。
2. **自由飞行项 $\boldsymbol\Omega\cdot\nabla\psi$**：$\boldsymbol\Omega$ 是单位方向向量。在直角坐标中它沿一条轨迹不变，故 $\boldsymbol\Omega\cdot\nabla\psi=\nabla\cdot(\boldsymbol\Omega\psi)=\partial\psi/\partial s$，其中 $s$ 是沿飞行方向的距离。该项描述中子不碰撞地离开或进入空间微元，量纲为 $\Sigma_t\psi$；对控制体积分后，它变成界面上的定向净流出。
3. **总碰撞消失项 $\Sigma_t\psi$**：$\Sigma_t$ 是单位飞行距离内发生任一相互作用的概率，$\lambda_t=1/\Sigma_t$ 是总平均自由程。总碰撞使中子离开当前 $(E,\boldsymbol\Omega)$ 状态，所以位于损失端；它包括散射造成的状态改变，并不等于净吸收。若没有产生源，纯衰减关系为 $\psi(s)=\psi(0)\exp(-\Sigma_t s)$。
4. **散射进入项**：微分截面 $\Sigma_s(\mathbf r,E'\!\to E,\boldsymbol\Omega'\!\to\boldsymbol\Omega)$ 给出中子在碰撞后进入能量区间 $\mathrm dE$、立体角 $\mathrm d\Omega$ 的概率密度。对全部碰撞前能量和方向积分，得到当前状态的总散射源。能量积分使不同能量发生非局部耦合，角度积分使不同方向发生耦合；弹性散射、非弹性散射以及多群散射矩阵都包含在这一形式中。
5. **瞬发裂变源**：$\nu_p(E')\Sigma_f(\mathbf r,E')\phi(\mathbf r,E',t)$ 是能量 $E'$ 附近单位时间、单位体积产生的瞬发裂变中子数，对 $E'$ 积分汇总所有裂变中子的产生。$\chi_p(E)$ 决定新生中子的能量分布，$1/(4\pi)$ 表示发射方向各向同性；因为 $\phi$ 已完成方向积分，这里不能再次乘以角通量的方向积分。
6. **缓发中子源**：第 $i$ 组先驱核以速率 $\lambda_i C_i$ 衰变并释放中子，$\chi_{d,i}(E)$ 和 $1/(4\pi)$ 分别给出其能谱和各向同性方向分布。它不直接正比于当前裂变率，而由过去的裂变历史通过 $C_i$ 记忆下来，这是反应堆瞬态中功率响应具有惯性的主要原因。
7. **独立外源 $Q$**：表示不依赖当前中子场的已知源，例如外中子束、同位素源或固定源计算中的给定体积源。它的量纲与 $\Sigma_t\psi$ 相同。固定源问题和无外源临界本征值问题的数学性质不同，不能在没有外源时仍把 $Q$ 当作任意正项保留。

这里 $\chi_p$ 与 $\chi_{d,i}$ 分别为瞬发谱和第 $i$ 组缓发谱，$\lambda_i$ 为缓发先驱核衰变常数，$C_i$ 为先驱核浓度。缓发先驱核满足

$$
\boxed{
\frac{\partial C_i}{\partial t}
=\int_0^\infty \beta_i(E')\nu(E')\Sigma_f(\mathbf r,E')
\phi(\mathbf r,E',t)\,\mathrm dE'
-\lambda_i C_i
}.
\tag{5.270}
$$

$\beta_i$ 是第 $i$ 组缓发中子份额，$\nu$ 是每次裂变的总平均产额。式（5.269）采用 $\nu_p$ 表示瞬发产额，以避免与总产额重复计数。若使用单一缓发份额模型，常写成 $\nu_p=(1-\beta)\nu$、$\beta=\sum_i\beta_i$；若核数据库分别给出瞬发和缓发数据，则应直接遵循数据库定义。能谱通常按 $\int\chi(E)\,\mathrm dE=1$ 归一化。

式（5.269）中的 $\boldsymbol\Omega\cdot\nabla\psi$ 是中子沿直线自由飞行产生的**方向性对流项**，并不是流体携带中子的宏观速度项。对一般流体标量方程作形式对应时，可令存储系数为 $1/v$、广义对流矢量为 $\boldsymbol\Omega$；若坚持写成 $\rho\mathbf u$ 的形式，则相应 $\rho=1/v$、$\mathbf u=v\boldsymbol\Omega$。运动介质中的相对论速度变换、碰撞核运动以及先驱核随流体迁移需要额外模型，不能简单在中子输运方程中任意加入一个 $\mathbf u\cdot\nabla\psi$。

上述线性方程还隐含两个基本假设：中子之间不发生相互作用，且介质对入射中子的响应只由当前局部状态和核数据决定。因此，单个中子的历史可以看作“自由飞行—碰撞—再自由飞行”的 Markov 随机过程；大量中子的平均行为给出 Boltzmann 方程。这一对应关系正是 Monte Carlo 方法的基础。

#### Monte Carlo 求解的基本理论

Monte Carlo 方法不对空间、能量和方向逐项建立差分网格，而是直接抽样中子的随机历史，再用大量历史的平均值估计通量、反应率或 $k_{\mathrm{eff}}$。它与 Boltzmann 方程的联系可以通过**积分输运方程和 Neumann 级数**看清。令 $x=(\mathbf r,E,\boldsymbol\Omega)$ 表示相空间状态，$\varrho(x)$ 表示碰撞密度，$S_c(x)$ 表示独立外源经首次飞行形成的首次碰撞源。把自由飞行衰减和碰撞后的状态转移合并为核 $K(x'\!\to x)$，固定源问题可形式化地写成

$$
\varrho(x)=S_c(x)+\int K(x'\!\to x)\varrho(x')\,\mathrm dx'
\quad\Longleftrightarrow\quad
\varrho=(I-\mathcal K)^{-1}S_c
=\sum_{j=0}^{\infty}\mathcal K^jS_c .
$$

这里 $\mathcal K$ 是与核 $K$ 对应的积分算子。由于 $S_c$ 已是首次碰撞密度，级数各项依次对应首次、第二次、第三次等碰撞的贡献：$\mathcal KS_c$ 给出首次碰撞后产生的下一次碰撞，$\mathcal K^2S_c$ 给出再下一次碰撞，依此类推。Monte Carlo 随机行走就是在数值上抽样这个级数：按外源分布抽取一个源中子，按 $K$ 所表示的自由程、碰撞类型和出射状态分布逐次转移，最后对每次飞行或碰撞记分。大量历史的期望与积分方程的解相同；对于次临界固定源问题，级数和随机历史均以概率 1 终止。对增殖介质，则需通过权重、裂变中子储存或本征值代际迭代处理。

一条模拟历史通常包含以下步骤：

1. **抽取源状态**：按照外源 $Q$ 的空间、能量、方向和时间分布抽取 $(\mathbf r_0,E_0,\boldsymbol\Omega_0,t_0)$。若方向在 $4\pi$ 内各向同性，可用两个相互独立的均匀随机数 $\xi_1,\xi_2\in(0,1)$ 构造
   $$
   \mu=\cos\theta=2\xi_1-1,\qquad \varphi=2\pi\xi_2,
   $$
   $$
   \boldsymbol\Omega=(\sqrt{1-\mu^2}\cos\varphi,\ \sqrt{1-\mu^2}\sin\varphi,\ \mu).
   $$
   不能分别把三个方向余弦当作独立均匀随机数，否则方向和立体角分布都不正确。
2. **抽取自由飞行距离**：均匀总截面介质中，自由程密度为 $p(s)=\Sigma_t e^{-\Sigma_t s}$，由逆变换抽样得到
   $$
   s=-\frac{\ln\xi}{\Sigma_t}.
   $$
   非均匀介质应沿轨迹累计光学厚度，求解 $\int_0^s\Sigma_t(\mathbf r_0+s'\boldsymbol\Omega)\,\mathrm ds'=-\ln\xi$，或使用 delta-tracking 等等效算法。若粒子先到达材料或外边界，就处理界面或泄漏，再继续飞行。
3. **抽取碰撞类型**：在碰撞点，各反应道的模拟概率为 $p_x=\Sigma_x/\Sigma_t$。根据离散随机数选择散射、俘获、裂变等事件。总截面因此决定“何时碰撞”，分截面比值决定“发生何种碰撞”。
4. **抽取碰撞后的能量和方向**：按归一化微分散射核抽取联合状态 $(E,\boldsymbol\Omega)$。这一步对应 Boltzmann 方程右端的二重积分；热运动、弹性散射运动学、非弹性能级和散射角分布均由核数据及相应抽样律决定。
5. **处理裂变和新中子**：按 $\nu$、$\chi$ 及缓发数据确定新生中子的数目、能量、方向和发射时间。固定源模拟可继续跟踪这些次级中子；$k$ 本征值模拟通常把它们存入裂变源银行，供下一代使用。
6. **终止或改变权重**：粒子泄漏、被吸收或满足时间截止条件后终止。非模拟俘获、分裂和轮盘赌可降低方差，但必须同步调整权重。例如轮盘赌以 $p_{\mathrm{rr}}$ 存活时，存活粒子的权重由 $W$ 改为 $W/p_{\mathrm{rr}}$，死亡则为零，从而保持期望值不变。

最常用的通量估计器是**径迹长度估计器**。若第 $j$ 段径迹在区域 $V$、能群 $g$ 内的长度为 $\ell_j$、粒子权重为 $W_j$，则 $N$ 条源历史的群通量体积平均值可估计为

$$
\widehat\phi_{V,g}=\frac1{NV}\sum_j W_j\ell_j,
\qquad
\widehat R_{x,V,g}=\Sigma_{x,g}\widehat\phi_{V,g}.
$$

它利用一条轨迹在区域内的全部长度，通常比只统计碰撞次数具有更小的方差。也可以使用碰撞估计器、表面流估计器或点通量估计器，但它们的适用条件和奇异行为不同。非模拟方法改变的只是抽样概率和权重，正确实现时保持同一个 Boltzmann 期望解。

若独立历史的某个响应记分为 $X_j$，则样本均值和统计标准误为

$$
\overline X=\frac1N\sum_{j=1}^{N}X_j,
\qquad
s_X^2=\frac1{N-1}\sum_{j=1}^{N}(X_j-\overline X)^2,
\qquad
\operatorname{SE}(\overline X)=\frac{s_X}{\sqrt N}.
$$

因此统计误差通常按 $N^{-1/2}$ 下降：把标准误减半需要约 4 倍历史数。Monte Carlo 的这一收敛速率不随相空间维数增加而直接恶化，但强吸收、深穿透和稀有事件可能使相对方差很大，需要重要性抽样、权重窗、分裂/轮盘赌等方差缩减技术。

对于 $k$ 本征值问题，Monte Carlo 使用与确定性幂迭代相同的“裂变源迭代”思想：由第 $l$ 代裂变源银行产生中子，跟踪其泄漏、吸收、散射和裂变，收集第 $l+1$ 代裂变点，并用相邻代裂变中子数之比更新 $k$。每代源粒子数通常重新归一化。开始若干代为**非活跃代**，只用于使初始猜测的裂变源空间分布趋近基波本征分布；随后活跃代才用于统计 $k$、通量和功率。活跃代历史之间以及相邻代之间存在相关性，宜采用多批次或足够大的每代粒子数估计不确定度，并同时检查 $k$ 和裂变源分布是否收敛。统计涨落消失并不意味着核数据、几何或源收敛偏差也消失。

### 6.1.3 多群 $S_N$ 方程和 $k$ 本征值形式

确定性计算通常先把能量区间划分为 $G$ 个能群，再对方向变量进行离散。若第 $g$ 群覆盖 $E\in[E_g,E_{g-1}]$，定义群角通量

$$
\psi_g(\mathbf r,\boldsymbol\Omega,t)
=\int_{E_g}^{E_{g-1}}\psi(\mathbf r,E,\boldsymbol\Omega,t)\,\mathrm dE .
$$

把式（5.269）在每个能量区间上积分，便得到多群方程。群常数不是简单取区间内某一点的截面，而应以群内通量谱加权。例如

$$
\Sigma_{x,g}
=\frac{\int_g\Sigma_x(E)\psi(E)\,\mathrm dE}{\int_g\psi(E)\,\mathrm dE},
\qquad
\chi_g=\int_g\chi(E)\,\mathrm dE,
\qquad
\frac1{v_g}=\frac{\int_g v(E)^{-1}\psi(E)\,\mathrm dE}{\int_g\psi(E)\,\mathrm dE},
$$

散射群常数则同时包含出群 $g$ 和入群 $g'$ 的积分权重。实际计算用近似谱或迭代谱完成这些平均，所以能群结构本身也是一层物理近似；时间项中的 $v_g$ 定义尤其要与所用瞬态群常数保持一致。

多群方程仍含连续角度积分。离散纵标法不在每个方向上随意取平均，而是选取 $M$ 个求积节点 $\boldsymbol\Omega_m$ 和权重 $w_m$，把角度积分替换为求和：

$$
\int_{4\pi}f(\boldsymbol\Omega)\,\mathrm d\Omega
\approx\sum_{m=1}^{M}w_m f(\boldsymbol\Omega_m),
\qquad \sum_{m=1}^{M}w_m=4\pi.
$$

将多群方程分别在 $\boldsymbol\Omega=\boldsymbol\Omega_m$ 处求值，并用上式离散散射积分，就得到 $G\times M$ 个相互耦合的空间方程。权重归一化保证各向同性角通量 $\psi=C$ 严格给出 $\phi=4\pi C$；对称求积还应满足 $\sum_mw_m\boldsymbol\Omega_m=\mathbf 0$，并准确积分所选散射展开需要的低阶角矩。

群 $g$、方向 $m$ 的稳态多群方程为

$$
\boxed{
\begin{aligned}
&\boldsymbol\Omega_m\cdot\nabla\psi_{g,m}
+\Sigma_{t,g}\psi_{g,m}\\
&\quad=
\sum_{g'=1}^{G}\sum_{n=1}^{M}w_n
\Sigma_{s,g'\to g}(\boldsymbol\Omega_n\to\boldsymbol\Omega_m)
\psi_{g',n}\\
&\qquad+\frac{\chi_g}{4\pi k_{\mathrm{eff}}}
\sum_{g'=1}^{G}\nu\Sigma_{f,g'}\phi_{g'}
+Q_{g,m},
\qquad
\phi_g=\sum_{m=1}^{M}w_m\psi_{g,m}.
\end{aligned}}
\tag{5.271}
$$

这里已假定裂变中子方向各向同性。需要区分微分散射截面 $\Sigma_{s,g'\to g}(\boldsymbol\Omega'\to\boldsymbol\Omega)$（单位 $\mathrm{cm^{-1}\,sr^{-1}}$）与角矩展开系数 $\Sigma_{s,\ell,g'\to g}$（单位 $\mathrm{cm^{-1}}$）：在各向同性（$P_0$）散射下 $\Sigma_{s,g'\to g}(\boldsymbol\Omega'\to\boldsymbol\Omega)=\Sigma_{s,0,g'\to g}/(4\pi)$；保留线性各向异性（$P_1$）散射时，散射核为 $\frac{1}{4\pi}[\Sigma_{s,0,g'\to g}+3\Sigma_{s,1,g'\to g}(\boldsymbol\Omega'\cdot\boldsymbol\Omega)]$，相应右端散射源积分为 $\frac{1}{4\pi}\sum_{g'}[\Sigma_{s,0,g'\to g}\phi_{g'}+3\Sigma_{s,1,g'\to g}\boldsymbol\Omega_m\cdot\mathbf J_{g'}]$。若保留时间项，只需在左端加入 $v_g^{-1}\partial\psi_{g,m}/\partial t$，并恢复式（5.270）的缓发源。$S_N$ 角度求积应准确积分足够阶数的多项式，并与散射矩展开和反射方向相匹配。柱坐标和球坐标中的方向会随空间位置改变，还会出现角度再分布项，不能直接照搬上述直角坐标形式。

#### 离散方向与广义对流速度

方向 $\boldsymbol\Omega_m$ 是求积公式预先给定的**单位向量**，不是由通量梯度或材料界面计算出来的未知速度：

$$
\boldsymbol\Omega_m=(\Omega_{mx},\Omega_{my},\Omega_{mz}),
\qquad
\Omega_{mx}^2+\Omega_{my}^2+\Omega_{mz}^2=1.
$$

若用极角 $\theta_m$ 和方位角 $\varphi_m$ 表示，则

$$
\Omega_{mx}=\sqrt{1-\mu_m^2}\cos\varphi_m,\qquad
\Omega_{my}=\sqrt{1-\mu_m^2}\sin\varphi_m,\qquad
\Omega_{mz}=\mu_m=\cos\theta_m .
$$

$\mu_m$ 和 $\varphi_m$ 由所选的 $S_N$ 求积族给出。例如全三维水平对称 $S_2$ 使用
$\Omega_{mx},\Omega_{my},\Omega_{mz}=\pm1/\sqrt3$ 的 8 个组合，每个方向权重为 $\pi/2$。常见全三维水平对称 $S_N$ 求积有 $M=N(N+2)$ 个方向；二维上下半球折叠或乘积求积的方向数与权重应按各自定义计算，不能只凭名称套用方向数。

在通量形式的式（5.271）中，广义对流矢量就是无量纲的 $\boldsymbol\Omega_m$；若以角密度 $n_{\psi,g,m}=\psi_{g,m}/v_g$ 为未知量，则粒子的实际飞行速度为 $v_g\boldsymbol\Omega_m$。直角坐标下的对流项具体为

$$
\boldsymbol\Omega_m\cdot\nabla\psi_{g,m}
=\Omega_{mx}\frac{\partial\psi_{g,m}}{\partial x}
+\Omega_{my}\frac{\partial\psi_{g,m}}{\partial y}
+\Omega_{mz}\frac{\partial\psi_{g,m}}{\partial z}.
$$

在二维 $x$–$y$ 模型中，空间对流只使用 $\Omega_{mx}$ 和 $\Omega_{my}$，但 $\Omega_{mz}$ 仍参与三维方向的归一化、散射角和求积权重，不能把它简单置零后再把剩余二维向量归一化。

对控制体 $V_P$ 积分并使用散度定理，可直接看到该方向如何进入有限体积平衡：

$$
\int_{V_P}\boldsymbol\Omega_m\cdot\nabla\psi_{g,m}\,\mathrm dV
=\sum_{f\in\mathcal F_P}A_f\mu_{m,f}\psi_{g,m,f},
\qquad
\mu_{m,f}=\boldsymbol\Omega_m\cdot\mathbf n_f .
$$

因此，穿过界面的实际法向速度为 $v_g\mu_{m,f}$，而通量形式方程中的法向系数为 $\mu_{m,f}$。$\mu_{m,f}>0$ 表示离开单元，$\mu_{m,f}<0$ 表示进入单元，$\mu_{m,f}=0$ 表示该离散方向与界面相切、不直接穿过界面。后续式（5.283）的迎风选择正是由这个符号决定的。

#### 入流边界、非负性与有界性

一阶 $S_N$ 方程是沿各离散方向传播的双曲型方程，所以只能在物理外边界的**入射方向**规定值：

$$
\psi_{g,m}(\mathbf r_b)=\psi^{\mathrm{in}}_{g,m}(\mathbf r_b),
\qquad \mu_{m,f}<0.
$$

真空边界取 $\psi^{\mathrm{in}}_{g,m}=0$，出射方向 $\mu_{m,f}>0$ 由区域内方程求得，不能再额外给定。镜面反射或白反射把入射方向与已知的出射方向耦合，周期边界则与配对边界耦合。瞬态问题还需给定所有群和方向的初值 $\psi_{g,m}(\mathbf r,0)$。这些条件共同使问题封闭；若对所有方向同时强加同一边界值，通常会形成过定条件。

有界性可以从单方向特征线方程理解。把右端所有散射、裂变和外源暂记为 $q_{g,m}$，沿 $\boldsymbol\Omega_m$ 的坐标 $s$ 有

$$
\frac{\mathrm d\psi_{g,m}}{\mathrm ds}+\Sigma_{t,g}\psi_{g,m}=q_{g,m},
$$

从而

$$
\psi_{g,m}(s)=\psi_{g,m}(0)
\exp\!\left[-\int_0^s\Sigma_{t,g}\,\mathrm ds'\right]
+\int_0^s q_{g,m}(s')
\exp\!\left[-\int_{s'}^s\Sigma_{t,g}\,\mathrm ds''\right]\mathrm ds' .
$$

只要入流、初值和源均非负，连续方程就保持角通量非负。若 $\Sigma_t>0$ 且 $\Sigma_t$ 与 $q$ 沿该段为常数，还可直接估计
$0\le\psi(s)\le\max\{\psi(0),q/\Sigma_t\}$；纯吸收且 $q=0$ 时则严格指数衰减。一般增殖系统的总上界还取决于散射和裂变源以及问题的次临界性，而 $k$ 本征函数本身可任意乘常数，所以其绝对幅值必须另行归一化。一阶迎风冻结源迭代继承了非负性，菱形差分等高阶格式则可能产生负值，详见第6.6.1节。

$\lvert\boldsymbol\Omega_m\rvert=1$ 表示方向向量本身没有额外放大因子；显式时间推进的步长受实际飞行速度 $v_g$ 限制，见第6.6.2节。

#### $k$ 本征值如何出现及其物理意义

对于无独立外源的稳态问题，令 $Q_{g,m}=0$，并暂时略去时间项和缓发源。把自由飞行及边界泄漏记为 $\mathsf L$，散射进入算子记为 $\mathsf S$，裂变产生算子记为 $\mathsf F$，则式（5.271）可写为

$$
\underbrace{(\mathsf L+\Sigma_t-\mathsf S)}_{\displaystyle \mathsf A}\boldsymbol\Psi
=\mathsf F\boldsymbol\Psi .
$$

$\mathsf A$ 表示泄漏、吸收以及散射的净迁移，$\mathsf F\boldsymbol\Psi$ 表示裂变中子产生。对任意给定几何和材料，齐次方程 $\mathsf A\boldsymbol\Psi=\mathsf F\boldsymbol\Psi$ 一般没有非零正解：若产生持续大于损失，中子数会增长；若产生小于损失，中子数会衰减。只有恰好临界的系统才能直接维持非零稳态。

为求出任意系统的**临界基波形状**，设想把每次裂变的产额从 $\nu$ 调整为 $\nu/k_{\mathrm{eff}}$，使这个辅助系统恰好临界。于是

$$
\boxed{
\mathsf A\boldsymbol\Psi
=\frac1{k_{\mathrm{eff}}}\mathsf F\boldsymbol\Psi
\quad\Longleftrightarrow\quad
\mathsf A^{-1}\mathsf F\boldsymbol\Psi
=k_{\mathrm{eff}}\boldsymbol\Psi
}.
$$

因此，$k_{\mathrm{eff}}$ 不是人为指定后去逼近的答案，而是与正基波通量一起求出的本征值。若采用 $\mathsf A\boldsymbol\Psi=\lambda\mathsf F\boldsymbol\Psi$ 的约定，则 $\lambda=1/k_{\mathrm{eff}}$；比较不同程序时必须先核对本征值定义。在通常的正性和不可约条件下，最大正本征值对应唯一的正基波本征函数（幅值待定），这就是临界计算所求的物理模态。

对本征模态作全空间、方向和能量积分，可得“裂变产生率 $=k_{\mathrm{eff}}\times$ 损失率”。所以 $k_{\mathrm{eff}}$ 也表示相邻两代中子数的渐近比值：$k_{\mathrm{eff}}>1$ 时未缩放系统的产生大于损失，基波中子数趋于增长；$k_{\mathrm{eff}}<1$ 时趋于衰减；$k_{\mathrm{eff}}=1$ 时达到临界。这里的 $1/k_{\mathrm{eff}}$ 是为构造稳态本征问题而引入的**数学缩放**，不是瞬态计算中每一步都应对真实裂变截面施加的物理修正。

本征函数 $\boldsymbol\Psi$ 给出临界状态下的空间—能量—方向通量形状。由于齐次方程两边可乘同一常数，它本身不决定绝对功率，必须根据目标功率或总裂变率归一化。除最大本征值外，还存在较小的高阶本征值和通常变号的高阶空间模态；它们决定幂迭代的收敛速度，并用于分析空间谐波、功率倾斜和氙振荡。

还应注意 $k$ 本征值与 $\alpha$ 时间本征值的区别。$k$ 通过缩放裂变源寻找稳态基波，而 $\alpha$ 通过假设真实瞬态解按 $e^{\alpha t}$ 演化来刻画自然增长或衰减率；无反馈基波中，$\alpha>0$、$=0$、$<0$ 分别对应增长、临界和衰减。二者临界判据一致，但数值一般不相等，也不能把 $k-1$ 直接当作时间增长率。存在独立外源的次临界固定源问题可直接求稳态响应，不需要再把它改写成 $k$ 本征值问题。

积分整个区域后，还可以把有效增殖因数解释为

$$
\boxed{
k_{\mathrm{eff}}=\frac{\mathcal P_f}{\mathcal L+\mathcal A},
\qquad
\mathcal P_f=\int_V\!\int_0^\infty\nu\Sigma_f\phi\,\mathrm dE\,\mathrm dV
}.
\tag{5.272}
$$

其中 $\mathcal L$ 是穿过外边界的净流出率，$\mathcal A$ 是总吸收率。该等式应与离散本征方程的守恒平衡一致；存在独立外源时，简单用总产生量除以总损失量并不能替代式（5.271）的本征值求解。

### 6.1.4 $P_1$ 近似与 Fick 扩散律

当角通量只保留前两个角矩时，

$$
\boxed{
\psi(\mathbf r,\boldsymbol\Omega)
\approx\frac1{4\pi}
\left[\phi(\mathbf r)+3\boldsymbol\Omega\cdot\mathbf J(\mathbf r)\right]
}.
\tag{5.273}
$$

对单群或已经整理好的群方程分别取零阶和一阶角矩，可得

$$
\boxed{
\frac1v\frac{\partial\phi}{\partial t}
+\nabla\cdot\mathbf J+\Sigma_t\phi=S_0,
\qquad
\frac1v\frac{\partial\mathbf J}{\partial t}
+\frac13\nabla\phi+\Sigma_{\mathrm{tr}}\mathbf J=\mathbf Q_1
}.
\tag{5.274}
$$

$S_0$ 包含散射、裂变和外源的零阶矩；一阶方程已将本群一阶散射矩 $\Sigma_{s,1}\mathbf J$ 移至左端合并为输运截面 $\Sigma_{\mathrm{tr}}=\Sigma_t-\Sigma_{s,1}$，因此右端 $\mathbf Q_1$ 仅代表外源（以及多群情形下的群间一阶散射）的一阶矩，不再重复包含本群一阶散射。若一阶中子流比通量更快达到准稳态，可忽略 $v^{-1}\partial\mathbf J/\partial t$，并在线性各向异性散射、各向同性外源（$\mathbf Q_1=\mathbf 0$）条件下得到 Fick 定律：

$$
\boxed{
\mathbf J=-D\nabla\phi,
\qquad
D=\frac1{3\Sigma_{\mathrm{tr}}},
\qquad
\Sigma_{\mathrm{tr}}=\Sigma_t-\Sigma_{s,1}
}.
\tag{5.275}
$$

$\Sigma_{s,1}$ 是一阶散射矩；在线性各向异性单群散射下可写为 $\bar\mu_0\Sigma_s$，其中 $\bar\mu_0$ 是平均散射余弦。多群计算应使用与群常数库相一致的输运修正定义，而不能在未核对约定时把全部群间散射机械地代入 $\Sigma_{\mathrm{tr}}$。

由此得到常用的稳态多群扩散本征值方程：

$$
\boxed{
-\nabla\cdot(D_g\nabla\phi_g)
+\Sigma_{r,g}\phi_g
=\sum_{g'\ne g}\Sigma_{s,g'\to g}\phi_{g'}
+\frac{\chi_g}{k_{\mathrm{eff}}}
\sum_{g'=1}^{G}\nu\Sigma_{f,g'}\phi_{g'}
+Q_g
},
\tag{5.276}
$$

其中移除截面为

$$
\boxed{
\Sigma_{r,g}=\Sigma_{t,g}-\Sigma_{s,g\to g}
=\Sigma_{a,g}+\sum_{g'\ne g}\Sigma_{s,g\to g'}
}.
\tag{5.277}
$$

第二个等号适用于通常的二体散射群平衡；$(n,2n)$ 等多中子产生反应若单独建模，应按实际粒子数平衡增加相应产生项。扩散近似把未知量从每个“单元—能群—方向”减少为每个“单元—能群”，所以适合全堆扩散和粗网格计算。扩散项不是对式（5.269）再额外添加的物理机制，而是对定向输运的闭合近似；在同一未知量上同时保留完整对流算子和独立扩散算子会造成重复建模。

在真空、强吸收体、窄缝、点源附近或只有几个平均自由程的区域内，角通量通常高度各向异性，$P_1$ 假设可能失效。此时应使用 $S_N$、高阶 $P_N$/SP$_N$、特征线法或其他输运模型，而不是仅靠加密网格弥补模型误差。

### 6.1.5 FVM、FDM 和 FEM 共用的代数形式

三种确定性空间离散最终都把固定源或本征值问题写成

$$
\boxed{
\mathsf A\mathbf x=\frac1{k_{\mathrm{eff}}}\mathsf F\mathbf x+\mathbf q
}.
\tag{5.278}
$$

$\mathbf x$ 可以是包含所有方向的多群角通量 $\boldsymbol\Psi$，也可以只是多群标量通量 $\boldsymbol\Phi$。$\mathsf A$ 包含存储、对流、扩散、移除以及移入左端的散射项，$\mathsf F$ 包含裂变谱和 $\nu\Sigma_f$。临界本征值问题中 $\mathbf q=0$；固定源问题通常令 $k_{\mathrm{eff}}=1$ 并保留实际外源，或根据明确的次临界增殖模型处理裂变项。

- **FVM** 对每个控制体积分守恒方程，通过共享界面通量保证局部和全局守恒，适合复杂材料分区及非结构网格。
- **FDM** 在结构网格节点或单元中心直接近似导数，模板简洁；规则网格上常可得到与 FVM 相同的系数，但材料界面和边界处理必须与守恒通量一致。
- **FEM** 从弱形式出发，在单元上用形函数表示通量，适合非结构几何和高阶近似。扩散方程常用连续 Galerkin FEM；一阶 $S_N$ 对流方程常用间断 Galerkin、迎风稳定化、最小二乘或自共轭角通量形式，不能把无稳定化的中心 Galerkin 格式当作普遍可靠选择。

因此，“采用 FVM/FEM/FDM”并没有改变中子输运的物理近似层次。必须分别说明：采用完整输运还是扩散模型、如何离散能量和方向，以及最后如何离散空间。

## 6.2 输运与扩散方程的有限体积空间离散

本节只处理**空间**离散。时间导数暂时保留为 $\mathrm d/\mathrm dt$（半离散形式），时间推进留到第6.3节；稳态问题直接令时间项为零。推导分四步：把方程在控制体上积分；用散度定理把对流项或扩散项变成界面通量之和；用单元中心值近似界面通量；整理成每个单元一行的代数方程。

### 6.2.1 控制体、界面与离散守恒

采用单元中心有限体积法：网格单元本身就是控制体 $V_P$，未知量是单元平均值。单元 $P$ 的边界由若干界面 $f\in\mathcal F_P$ 组成，每个界面有面积 $A_f$、单位外法向 $\mathbf n_f$，内部界面另一侧是邻接单元 $N$。二维问题中 $V_P$ 为单元面积、$A_f$ 为边长（按单位厚度计）。

![单元中心控制体、界面外法向与入射/出射面](figures/chap6/nfvm-01-control-volume.svg)

**图6.2-1** 单元中心控制体。对给定飞行方向 $\boldsymbol\Omega_m$，每个界面按 $\mu_{m,f}=\boldsymbol\Omega_m\cdot\mathbf n_f$ 的符号分为出射面（取本单元值）和入射面（取邻接单元值）。

定义单元平均值

$$
\psi_{g,m,P}=\frac1{V_P}\int_{V_P}\psi_{g,m}\,\mathrm dV .
\tag{5.279}
$$

对闭合多面体有一个简单而重要的**几何守恒恒等式**：

$$
\sum_{f\in\mathcal F_P}A_f\mathbf n_f=\mathbf 0,
\qquad\text{因此}\qquad
\sum_{f}A_f\max(\mu_{m,f},0)=\sum_{f}A_f\max(-\mu_{m,f},0).
\tag{5.280}
$$

第二式说明：对任意固定方向，单元的“出射投影面积”等于“入射投影面积”。第6.6节将用它证明迎风系数矩阵对角占优。另一个守恒要求是：同一内部界面从 $P$、$N$ 两侧看到的数值通量必须大小相等、方向相反，这样对全部单元求和时内部通量两两抵消，只剩外边界泄漏。

### 6.2.2 $S_N$ 控制体平衡

**第一步：积分。** 把式（5.271）（保留时间项）在 $V_P$ 上积分：

$$
\int_{V_P}\frac1{v_g}\frac{\partial\psi_{g,m}}{\partial t}\,\mathrm dV
+\int_{V_P}\boldsymbol\Omega_m\cdot\nabla\psi_{g,m}\,\mathrm dV
+\int_{V_P}\Sigma_{t,g}\psi_{g,m}\,\mathrm dV
=\int_{V_P}q_{g,m}\,\mathrm dV ,
$$

其中 $q_{g,m}$ 汇总散射、裂变和外源，其组装见第6.5.1节。

**第二步：散度定理。** $\boldsymbol\Omega_m$ 是常向量，故 $\boldsymbol\Omega_m\cdot\nabla\psi=\nabla\cdot(\boldsymbol\Omega_m\psi)$，体积分化为界面积分：

$$
\int_{V_P}\nabla\cdot(\boldsymbol\Omega_m\psi_{g,m})\,\mathrm dV
=\oint_{\partial V_P}(\boldsymbol\Omega_m\cdot\mathbf n)\,\psi_{g,m}\,\mathrm dA
=\sum_{f\in\mathcal F_P}\int_{A_f}(\boldsymbol\Omega_m\cdot\mathbf n_f)\,\psi_{g,m}\,\mathrm dA .
$$

**第三步：数值求积。** 每个界面用一个积分点（面心值 $\psi_{g,m,f}$），单元内材料均匀时体积分用单元平均值表示：

$$
\boxed{
\frac{V_P}{v_g}\frac{\mathrm d\psi_{g,m,P}}{\mathrm dt}
+\sum_{f\in\mathcal F_P}A_f\,\mu_{m,f}\,\psi_{g,m,f}
+V_P\Sigma_{t,g,P}\psi_{g,m,P}
=V_Pq_{g,m,P}
},
\qquad \mu_{m,f}=\boldsymbol\Omega_m\cdot\mathbf n_f .
\tag{5.281}
$$

到这里唯一尚未确定的是**界面值 $\psi_{g,m,f}$ 如何由单元值给出**。不同的选择就是不同的空间格式。

角度积分量由同一组单元值按求积公式得到：

$$
\boxed{
\phi_{g,P}=\sum_{m=1}^{M}w_m\psi_{g,m,P},
\qquad
\mathbf J_{g,P}=\sum_{m=1}^{M}w_m\boldsymbol\Omega_m\psi_{g,m,P}
}.
\tag{5.282}
$$

### 6.2.3 一阶迎风格式及单元系数

中子沿 $\boldsymbol\Omega_m$ 飞行，界面上的值应取自**上游**单元：

$$
\boxed{
\psi_{g,m,f}=
\begin{cases}
\psi_{g,m,P},&\mu_{m,f}\ge0\quad\text{（出射面）},\\
\psi_{g,m,N},&\mu_{m,f}<0\quad\text{（入射面）},
\end{cases}}
\tag{5.283}
$$

即 $\mu_{m,f}\psi_{g,m,f}=\max(\mu_{m,f},0)\,\psi_{g,m,P}-\max(-\mu_{m,f},0)\,\psi_{g,m,N}$。代入式（5.281）的稳态形式，把含 $\psi_{g,m,P}$ 的项留在左端、邻接值移到右端，得到单元代数方程

$$
\boxed{
\begin{aligned}
a_{P,g,m}\psi_{g,m,P}
&=\sum_{N\in\mathcal N_P}a_{N,g,m}\psi_{g,m,N}+b_{g,m,P},\\
a_{N,g,m}&=A_f\max(-\mu_{m,f},0),\\
a_{P,g,m}&=V_P\Sigma_{t,g,P}
+\sum_{f\in\mathcal F_P}A_f\max(\mu_{m,f},0),\\
b_{g,m,P}&=V_Pq_{g,m,P}+b^{\mathrm{in}}_{g,m,P}.
\end{aligned}}
\tag{5.284}
$$

$b^{\mathrm{in}}$ 是已知入流边界的贡献（第6.4节）。瞬态计算在 $a_P$ 和 $b$ 中各增加一个时间项（第6.3节）。对于非负源和非负入流，该格式保持非负性；代价是一阶数值耗散。

**输运扫描。** 式（5.284）中单元 $P$ 只依赖自己的上游邻居。只要按“上游先于下游”的顺序逐单元计算，每个单元只需一次除法 $\psi_P=(\sum a_N\psi_N+b_P)/a_P$，不必组装全局矩阵。这称为**输运扫描**，一次扫描的工作量与单元数成正比。

![结构网格上两个方向象限的扫描顺序](figures/chap6/nfvm-02-sweep-order.svg)

**图6.2-2** 结构网格上的扫描顺序。数字是依赖层级：同一层级的单元互不依赖，可以并行；不同方向象限从不同角点起扫。

在非结构网格上，为每个离散方向建立上游依赖图（$\mu_{m,f}>0$ 时连一条由 $P$ 指向 $N$ 的边），用拓扑排序（Kahn 算法）得到扫描顺序。若依赖图中有环，则该方向无法单次扫完。本项目对无环方向直接扫描，对有环方向自动改为组装稀疏矩阵并用 GMRES 求解。反射边界和散射耦合仍需在外层迭代中处理。

### 6.2.4 菱形差分与指数格式

考察一维单群、单方向单元：入流和出流角通量为 $\psi_{\mathrm{in}}$、$\psi_{\mathrm{out}}$，单元平均值为 $\bar\psi$，单元光学厚度 $\tau=\Sigma_t h/|\mu|$。单元平衡是精确的：

$$
|\mu|(\psi_{\mathrm{out}}-\psi_{\mathrm{in}})+\Sigma_t h\,\bar\psi=hq .
\tag{5.285}
$$

一个方程含两个未知量 $\bar\psi$、$\psi_{\mathrm{out}}$，必须补充一个**封闭关系**。一阶迎风取 $\psi_{\mathrm{out}}=\bar\psi$。菱形差分假设单元内线性分布：

$$
\boxed{
\bar\psi=\frac12(\psi_{\mathrm{in}}+\psi_{\mathrm{out}})
}.
\tag{5.286}
$$

代入式（5.285），对任意 $\mu\ne0$（$\psi_{\mathrm{in}}$ 与 $\psi_{\mathrm{out}}$ 按飞行方向定义）可得

$$
\boxed{
\bar\psi=\frac{|\mu|\psi_{\mathrm{in}}+\dfrac h2q}
{|\mu|+\dfrac{\Sigma_t h}{2}},
\qquad
\psi_{\mathrm{out}}=2\bar\psi-\psi_{\mathrm{in}}
}.
\tag{5.287}
$$

该格式在光滑解上具有二阶精度，但粗光学厚度网格上可能出现负通量和振荡（判据见第6.6.1节）。直接把负值截为零会改变粒子数平衡；若使用负通量修正，必须同时检查其守恒性和对相邻单元的影响。

对同一单元精确积分常系数特征线方程，可得到指数格式

$$
\boxed{
\psi_{\mathrm{out}}=\psi_{\mathrm{in}}e^{-\tau}
+\frac{q}{\Sigma_t}(1-e^{-\tau}),
\qquad
\bar\psi=\psi_{\mathrm{in}}\frac{1-e^{-\tau}}{\tau}
+\frac{q}{\Sigma_t}\left[1-\frac{1-e^{-\tau}}{\tau}\right]
}.
\tag{5.288}
$$

$\Sigma_t\to0$ 时应使用极限形式或稳定的指数函数求值。指数关系也是特征线法、指数加权和高精度有限体积格式的基础。

![三种单元封闭关系在两种光学厚度下的比较](figures/chap6/nfvm-03-cell-schemes.svg)

**图6.2-3** 无源单元中三种封闭关系的比较。(a) $\tau=1$：菱形差分最接近精确出流值；(b) $\tau=4$：菱形差分给出负的出流通量，一阶迎风保持为正但衰减不足。

### 6.2.5 受限二阶重构（MUSCL）与延迟修正

多维非结构网格上提高精度的常用做法是对上游单元做线性重构。面值写为

$$
\psi_{g,m,f}^{\mathrm{HO}}
=\psi_{U}+\alpha_U\,\nabla\psi_U\cdot(\mathbf x_f-\mathbf x_U),
\qquad 0\le\alpha_U\le1,
\tag{5.289}
$$

下标 $U$ 表示该面的上游单元。梯度 $\nabla\psi_U$ 由 Green–Gauss 公式得到，限制器 $\alpha_U$（Barth–Jespersen 或 Venkatakrishnan）保证重构值不超出邻域的最大、最小值。为了不破坏扫描结构，高阶部分放在右端作**延迟修正**：矩阵仍用式（5.284）的迎风系数，把

$$
\delta_f=\psi_f^{\mathrm{HO}}-\psi_U,
\qquad
b_U\leftarrow b_U-A_f|\mu_{m,f}|\,\delta_f,
\qquad
b_D\leftarrow b_D+A_f|\mu_{m,f}|\,\delta_f
\tag{5.290}
$$

用上一次迭代值计算后加到上游单元 $U$ 和下游单元 $D$ 的右端。两侧修正量大小相等、符号相反，所以守恒性不变；出射边界面同样要用重构值计算泄漏。本项目的实现还在重构面值将要为负时把 $\delta_f$ 截到 $-\psi_U$。需要注意：限制器使格式依赖解本身，迭代收敛条件要同时检查角通量变化；实测收敛阶通常低于名义二阶（第6.2.6节的验证算例中约为1.4）。

### 6.2.6 多群扩散方程的有限体积系数

扩散方程式（5.276）对单元 $P$ 积分，对扩散项用散度定理：

$$
\int_{V_P}-\nabla\cdot(D_g\nabla\phi_g)\,\mathrm dV
=\sum_{f\in\mathcal F_P}A_fJ_{g,n,f},
\qquad
J_{g,n,f}=-D_g\nabla\phi_g\cdot\mathbf n_f .
$$

保留时间导数时，半离散平衡为

$$
\boxed{
\frac{V_P}{v_g}\frac{\mathrm d\phi_{g,P}}{\mathrm dt}
+\sum_{f\in\mathcal F_P}A_fJ_{g,n,f}
+V_P\Sigma_{r,g,P}\phi_{g,P}
=V_PS_{g,P}
}.
\tag{5.291}
$$

**界面扩散系数的推导。** 设正交内部界面两侧单元中心到界面的距离为 $d_{Pf}$、$d_{Nf}$，$d_{PN}=d_{Pf}+d_{Nf}$。两个单元的材料不同，$\phi$ 在界面连续但斜率跳变。在两侧分别用单侧差分写出通量，令它们相等：

$$
J_{g,n,f}=D_{g,P}\frac{\phi_{g,P}-\phi_{g,f}}{d_{Pf}}
=D_{g,N}\frac{\phi_{g,f}-\phi_{g,N}}{d_{Nf}} .
\tag{5.292}
$$

由第二个等号解出界面值

$$
\phi_{g,f}=\frac{(D_{g,P}/d_{Pf})\,\phi_{g,P}+(D_{g,N}/d_{Nf})\,\phi_{g,N}}
{D_{g,P}/d_{Pf}+D_{g,N}/d_{Nf}},
\tag{5.293}
$$

代回任一侧即得

$$
\boxed{
J_{g,n,f}=\frac{D_{g,\mathrm{eff}}}{d_{PN}}(\phi_{g,P}-\phi_{g,N}),
\qquad
D_{g,\mathrm{eff}}
=\frac{d_{PN}}{d_{Pf}/D_{g,P}+d_{Nf}/D_{g,N}}
}.
\tag{5.294}
$$

![两种材料界面上的通量分布与连续扩散流](figures/chap6/nfvm-04-interface-diffusion.svg)

**图6.2-4** 扩散系数跳变处的单元间通量。两侧扩散流相等要求扩散系数小的一侧梯度更陡；跨界面直接连线会给出错误的界面值。

这相当于两段扩散阻力 $d_{Pf}/D_P$ 与 $d_{Nf}/D_N$ 串联；等距离时退化为调和平均 $2D_PD_N/(D_P+D_N)$。简单算术平均在扩散系数差异很大时可能产生不合理的界面流。非正交网格按第2章采用“主扩散项加非正交修正”，修正项可延迟显式处理，但共享界面的总通量必须守恒。

定义界面扩散导纳 $G_{g,f}=A_fD_{g,\mathrm{eff}}/d_{PN}$，代入式（5.291）的稳态形式并整理：

$$
\boxed{
\begin{aligned}
a_{P,g}\phi_{g,P}
&=\sum_N G_{g,f}\phi_{g,N}+b_{g,P},\\
a_{P,g}&=V_P\Sigma_{r,g,P}
+\sum_fG_{g,f}+G^{\mathrm{ext}}_{g,P},\\
b_{g,P}&=V_PS_{g,P}+b^{\mathrm{ext}}_{g,P}.
\end{aligned}}
\tag{5.295}
$$

$G^{\mathrm{ext}}$ 和 $b^{\mathrm{ext}}$ 分别来自外边界的对角项和源项（第6.4.3节），上式中的 $\sum_f G_{g,f}$ 仅对单元 $P$ 的内部界面求和。系数矩阵对称，非对角元为 $-G_{g,f}$；群间耦合全部在 $S_{g,P}$ 中（第6.5.1节）。

**验证算例：$S_N$ 纯吸收指数衰减与多群解析扩散本征模（`attenuation_*`、`sn_critical`、`diffusion_*`）**

1. **纯吸收介质 $S_N$ 指数衰减（一阶迎风 vs. 二阶受限 MUSCL：`attenuation_16/64/triangles/ho_16/ho_64`）**
   - **算例描述**：单位正方形 $[0,1]^2$ 纯吸收介质（$\Sigma_t=1.0$、无散射），左边界入射单位角通量，其余真空，对应离散方向精确解析衰减 $\phi(x)=\sum_{\Omega_{m,x}>0}w_m\mathrm e^{-x/\Omega_{m,x}}$。对比 $16\times16$ 与 $64\times64$ 四边形网格的一阶迎风（式 5.283）、二阶受限 MUSCL 以及非结构三角形网格（$h=1/32$）。
   - **结果与分析**：如图5.51所示，一阶迎风 $L_2$ 误差由 $3.415\times10^{-2}$ 降至 $9.006\times10^{-3}$（$r=4$ 加密实测阶 **$0.961$**，非结构三角形 $9.873\times10^{-3}$）；改用二阶受限 MUSCL 后，误差骤降至 $4.918\times10^{-3}\to \mathbf{6.998\times10^{-4}}$（实测阶 **$1.407$**，64 格精度提升约 **$13\times$**），粒子数守恒残差均 $\le 9.96\times10^{-16}$。
2. **均匀反射 $S_N$ 临界与单群/两群解析扩散本征值（`sn_critical`、`diffusion_16/32`、`diffusion_two_group`）**
   - **算例描述与结果**：全反射均匀 $S_N$ 临界算例精确还原 $k_{\mathrm{eff}}=1.2000000000$（误差 $1.57\times10^{-12}$，伴随 $k^\dagger=1.2000000000$）；单位正方形零通量边界单群扩散（`16×16` 与 `32×32`）与解析离散本征值吻合至 $1.01\times10^{-12}$（$k_{\mathrm{eff}}=1.06404214\to 1.06160393$），相对连续解实测空间收敛阶精确为 **$2.0019$**；两群扩散本征值（图5.52）复现 $k_{\mathrm{eff}}=1.00610605$（误差 $1.11\times10^{-12}$），两群正弦通量剖面 $L_2$ 误差仅 $1.88\times10^{-13}$。

![纯吸收介质 SN 指数衰减：一阶迎风与二阶受限 MUSCL 对比](../validation/figures/neutron_attenuation.svg)

**图5.51** 纯吸收介质二维 $S_N$ 指数衰减中心线剖面（$N=16$）：一阶迎风、二阶受限 MUSCL 与解析解对比（64 格上 MUSCL 精度提升约 13 倍，粒子平衡残差 $<10^{-15}$）。

![二维两群扩散解析本征模数值解与解析解对比](../validation/figures/neutron_two_group.svg)

**图5.52** 二维均匀正方形两群扩散基波本征模（$32\times32$ 网格）：快群与热群归一化标量通量剖面与解析正弦模态完全重合（$k_{\mathrm{eff}}$ 误差 $1.11\times10^{-12}$）。

### 6.2.7 FEM 弱形式及 FDM 对应关系

对扩散方程式（5.276）乘以试探函数 $w_g$，分部积分并采用 Robin 边界 $J_n=\gamma\phi$，得到每组弱形式

$$
\boxed{
\begin{aligned}
&\int_VD_g\nabla w_g\cdot\nabla\phi_g\,\mathrm dV
+\int_V\Sigma_{r,g}w_g\phi_g\,\mathrm dV
+\int_{\partial V}\gamma w_g\phi_g\,\mathrm dA\\
&\quad-\sum_{g'\ne g}\int_V\Sigma_{s,g'\to g}w_g\phi_{g'}\,\mathrm dV\\
&\qquad=\frac1{k_{\mathrm{eff}}}\sum_{g'=1}^{G}
\int_V\chi_g\nu\Sigma_{f,g'}w_g\phi_{g'}\,\mathrm dV
+\int_Vw_gQ_g\,\mathrm dV .
\end{aligned}}
\tag{5.296}
$$

代入 $\phi_g=\sum_aN_a\phi_{g,a}$，即可得到扩散矩阵、移除质量矩阵、散射矩阵和裂变矩阵。Robin 边界在弱形式中自然产生面积分；反射边界 $\gamma=0$ 时该积分消失。瞬态项额外产生 $\int_Vw_gv_g^{-1}\dot\phi_g\,\mathrm dV$。

在规则长方体网格上，单元中心 FVM 与单元中心 FDM 通常具有相同五点和七点模板。顶点中心 FDM、有限差分节点法和 FEM 的自由度位置不同，不能仅按矩阵外观判断其材料界面处理是否等价。对 $S_N$ 方程，间断 FEM 在每个单元界面采用与式（5.283）相同的迎风数值通量，因此可以看作分片多项式有限体积思想的推广。

## 6.3 时间积分与缓发先驱核

### 6.3.1 半离散系统

把第6.2节的单元方程对所有单元、能群（和方向）排列起来，得到一组常微分方程。为书写简洁，下面以扩散未知量 $\boldsymbol\Phi$ 为例，$S_N$ 形式只需换成 $\boldsymbol\Psi$：

$$
\boxed{
\begin{aligned}
\mathsf M_v\frac{\mathrm d\boldsymbol\Phi}{\mathrm dt}
&=\left(\mathsf F_p-\mathsf A\right)\boldsymbol\Phi
+\sum_{i=1}^{I}\mathsf D_i\mathbf C_i+\mathbf Q,\\
\frac{\mathrm d\mathbf C_i}{\mathrm dt}
&=\mathsf P_{d,i}\boldsymbol\Phi-\lambda_i\mathbf C_i .
\end{aligned}}
\tag{5.297}
$$

各矩阵的含义如下：

| 符号 | 内容 | 单元 $P$ 上的元素 |
|---|---|---|
| $\mathsf M_v$ | $1/v$ 质量阵（对角） | $V_P/v_g$ |
| $\mathsf A$ | 泄漏、移除、群间散射（二维有限高度堆芯另含轴向泄漏 $V_PD_gB_z^2$） | 式（5.295） |
| $\mathsf F_p$ | 瞬发裂变产生 | $V_P\chi_{p,g}(1-\beta)\nu\Sigma_{f,g'}$ |
| $\mathsf D_i$ | 先驱核衰变放出中子 | $V_P\chi_{d,i,g}\lambda_i$ |
| $\mathsf P_{d,i}$ | 先驱核产生（每单位体积） | $\beta_i\nu\Sigma_{f,g'}$ |

注意瞬态方程中**没有** $1/k_{\mathrm{eff}}$。

### 6.3.2 $\theta$ 格式

对式（5.297）第一式在 $[t^n,t^{n+1}]$ 上用 $\theta$ 加权：$\theta=1$ 为后向 Euler（一阶），$\theta=1/2$ 为 Crank–Nicolson（二阶）。后向 Euler 给出

$$
\boxed{
\left(\frac{\mathsf M_v}{\Delta t}+\mathsf A\right)\boldsymbol\Phi^{n+1}
=\frac{\mathsf M_v}{\Delta t}\boldsymbol\Phi^n
+\mathsf F_p\boldsymbol\Phi^{n+1}
+\sum_i\mathsf D_i\mathbf C_i^{n+1}
+\mathbf Q^{n+1}
}.
\tag{5.298}
$$

与第6.2节的单元系数相比，只是在对角元 $a_P$ 上增加 $V_P/(v_g\Delta t)$，在右端增加 $V_P\psi^n_P/(v_g\Delta t)$：$S_N$ 扫描和扩散组装的结构完全不变。

### 6.3.3 先驱核的代数消元

当先驱核停留在裂变位置（固体燃料）时，它的方程在每个单元内独立，可以解析消元，不需要与通量联立成更大的矩阵。后向 Euler 下

$$
\boxed{
\left(\frac1{\Delta t}+\lambda_i\right)\mathbf C_i^{n+1}
=\frac1{\Delta t}\mathbf C_i^n
+\mathsf P_{d,i}\boldsymbol\Phi^{n+1}
}
\quad\Longrightarrow\quad
\mathbf C_i^{n+1}=\frac{\mathbf C_i^n+\Delta t\,\mathsf P_{d,i}\boldsymbol\Phi^{n+1}}{1+\lambda_i\Delta t}.
\tag{5.299}
$$

代回式（5.298），缓发源分成两部分：正比于 $\boldsymbol\Phi^{n+1}$ 的部分并入左端裂变矩阵，只含旧值 $\mathbf C_i^n$ 的部分进入右端：

$$
\left[\frac{\mathsf M_v}{\Delta t}+\mathsf A-\mathsf F_p
-\sum_i\frac{\Delta t}{1+\lambda_i\Delta t}\,\mathsf D_i\mathsf P_{d,i}\right]\boldsymbol\Phi^{n+1}
=\frac{\mathsf M_v}{\Delta t}\boldsymbol\Phi^n
+\sum_i\frac{\mathsf D_i\mathbf C_i^n}{1+\lambda_i\Delta t}+\mathbf Q^{n+1}.
\tag{5.300}
$$

解出 $\boldsymbol\Phi^{n+1}$ 后再用式（5.299）更新先驱核。Crank–Nicolson 时同样可以精确消元：

$$
\mathbf C_i^{n+1}=\frac{1-\frac12\lambda_i\Delta t}{1+\frac12\lambda_i\Delta t}\mathbf C_i^n+\frac{\frac12\Delta t}{1+\frac12\lambda_i\Delta t}\mathsf P_{d,i}\left(\boldsymbol\Phi^n+\boldsymbol\Phi^{n+1}\right).
\tag{5.301}
$$

### 6.3.4 初始条件与临界归一化

瞬态通常从临界稳态出发。但由本征值计算得到的系统一般有 $k_0\ne1$，直接推进会立刻漂移。标准做法是：

1. 求稳态本征值 $k_0$ 和通量形状 $\boldsymbol\Phi_0$，按目标功率归一化；
2. 在整个瞬态中把 $\nu\Sigma_f$ 除以 $k_0$（只除一次），使扰动前的系统恰好临界；
3. 取平衡先驱核 $\mathbf C_i(0)=\mathsf P_{d,i}\boldsymbol\Phi_0/\lambda_i$；
4. 无扰动时应验证功率保持不变，再施加扰动。

若缓发能谱 $\chi_{d,i}$ 与瞬发能谱不同，步骤1的本征问题也必须用 $(1-\beta)\chi_p+\sum_i\beta_i\chi_{d,i}$ 组装，否则初值并不是瞬态方程的定态。本项目的单物理场稳态本征值装配只使用 $\chi_g$，给出独立缓发能谱时应先检查无扰动瞬态。

### 6.3.5 先驱核随流体迁移

液态燃料反应堆中先驱核随燃料盐流动，式（5.297）第二式要增加对流和扩散项，各单元的先驱核不再独立，上述逐单元消元失效。此时在每个时间步内交替求解“先驱核输运方程”和“通量方程”直到收敛；具体算法见[第9章](Chap9-neutron-heat-flow.md)。

时间步的稳定性与精度限制见第6.6.2节。

## 6.4 边界条件与材料界面处理

边界条件只改变与外边界相邻单元的方程：输运模型改变入射方向的界面值，扩散模型改变对角元和右端项。内部单元的系数与第6.2节完全相同，时间推进方式与第6.3节无关。

### 6.4.1 输运方程的入流、真空与反射边界

一阶双曲型输运方程只需在**入射方向**给定边界值。设 $\mathbf n$ 为区域外法向，则一般入流条件为

$$
\boxed{
\psi_{g}(\mathbf r_b,\boldsymbol\Omega_m)
=\psi^{\mathrm{in}}_{g}(\mathbf r_b,\boldsymbol\Omega_m),
\qquad \boldsymbol\Omega_m\cdot\mathbf n<0
}.
\tag{5.302}
$$

真空边界对应 $\psi^{\mathrm{in}}=0$，但出射角通量通常不为零。已知外中子束或相邻区域提供的角通量时，直接给定 $\psi^{\mathrm{in}}$。对式（5.284），边界入流贡献为

$$
b^{\mathrm{in}}_{g,m,P}
=\sum_{f\in\partial V_P\cap\Gamma}
A_f\max(-\mu_{m,f},0)\psi^{\mathrm{in}}_{g,m,f}.
$$

镜面反射要求入射方向 $\boldsymbol\Omega$ 与出射方向 $\boldsymbol\Omega^*$ 满足

$$
\boxed{
\boldsymbol\Omega^*=\boldsymbol\Omega-2(\boldsymbol\Omega\cdot\mathbf n)\mathbf n,
\qquad
\psi_b(\mathbf r_b,\boldsymbol\Omega)
=\beta\psi_b(\mathbf r_b,\boldsymbol\Omega^*)
},
\tag{5.303}
$$

其中 $\boldsymbol\Omega\cdot\mathbf n<0$，$\beta=1$ 为理想反射，$0\le\beta<1$ 可表示返照损失。离散角度集合应尽量使反射方向仍在集合中；否则需要角度插值，并检查插值是否保持入射、出射偏流平衡。反射条件把不同方向耦合起来，可以在角度外迭代中使用上一轮出射通量，也可以组装方向间矩阵。

白反射把返回中子在入射半球上各向同性重新分布。更一般的“镜面—白反射”模型可写成

$$
\boxed{
\psi_b(\boldsymbol\Omega)
=\beta\left[(1-\alpha_w)\psi_b(\boldsymbol\Omega^*)
+\frac{\alpha_w}{\pi}
\int_{\boldsymbol\Omega'\cdot\mathbf n>0}
(\boldsymbol\Omega'\cdot\mathbf n)\psi_b(\boldsymbol\Omega')
\,\mathrm d\Omega'\right]
},
\tag{5.304}
$$

其中 $\boldsymbol\Omega\cdot\mathbf n<0$，$\alpha_w$ 是白反射比例。因为平面半球的 $\int_{\Omega\cdot n<0}|\Omega\cdot n|\,\mathrm d\Omega=\pi$，该归一化保证 $\beta=1$ 时入射与出射积分偏流相等。离散实现应以同样的方向权重计算分子和分母，而不是直接对所有出射方向做不带权平均。

周期性边界把一侧入射通量映射到配对边界的出射通量，适用于无限晶格的重复单元；它不是一般的零梯度条件。无论是反射还是周期映射，都应检查配对位置、法向、方向权重以及离散守恒。

### 6.4.2 扩散真空、返照和外推边界

扩散模型不再保留入射角通量，因而要用偏流（partial neutron current）构造近似边界。由 $P_1$ 展开式（5.273）可得向外和向内的偏流

$$
\boxed{
J^+=\int_{\boldsymbol\Omega\cdot\mathbf n>0}
(\boldsymbol\Omega\cdot\mathbf n)\psi\,\mathrm d\Omega
=\frac{\phi_b}{4}+\frac{J_n}{2},
\qquad
J^-=\int_{\boldsymbol\Omega\cdot\mathbf n<0}
|\boldsymbol\Omega\cdot\mathbf n|\psi\,\mathrm d\Omega
=\frac{\phi_b}{4}-\frac{J_n}{2}
},
\tag{5.305}
$$

且 $J_n=J^+-J^-=-D\,\partial\phi/\partial n$。

![边界单元上的偏流与边界通量](figures/chap6/nfvm-05-boundary-partial-current.svg)

**图6.4-1** 扩散边界单元。不同边界条件给出出射偏流 $J^+$ 与入射偏流 $J^-$ 之间的不同关系，联立两点差分即可消去边界通量 $\phi_b$。

Marshak 真空条件令 $J^-=0$，所以 $J_n=\phi_b/2$。若边界返照系数定义为 $\beta=J^-/J^+$，则

$$
\boxed{
J_n=\gamma\phi_b,
\qquad
\gamma=\frac12\frac{1-\beta}{1+\beta}
}.
\tag{5.306}
$$

$\beta=0$ 给出 Marshak 真空，$\beta=1$ 给出零净流反射。Marshak 条件来自半球积分；Mark 条件则从特定离散方向求积得到，常见 $S_2$ 形式对应 $\gamma=1/\sqrt3$。这些系数取决于角度近似和边界模型，不应把不同文献中的 Robin 系数脱离定义直接互换。

工程扩散计算还常令通量在物理边界外的外推距离 $d_{\mathrm{ex}}$ 处为零。各向同性散射平面的输运理论给出近似 $d_{\mathrm{ex}}\simeq0.7104\lambda_{\mathrm{tr}}$，而 Marshak 近似对应 $2D=2\lambda_{\mathrm{tr}}/3$。这两种处理不是同一个边界条件。直接在真实物理表面施加 $\phi_b=0$ 会过强地抑制出射通量，尤其不适合作为一般真空输运边界的默认近似。[Noh 的边界条件比较](https://doi.org/10.7733/jnfcwt.2018.16.2.203)给出了 Marshak、Mark、零通量和返照条件的推导及数值差异。

### 6.4.3 Robin 边界的有限体积消元

设边界单元中心到边界的距离为 $d_{Pb}$，两点扩散通量为

$$
J_n=\frac{D_P}{d_{Pb}}(\phi_P-\phi_b).
$$

与齐次 Robin 条件 $J_n=\gamma\phi_b$ 联立，可消去未知的边界通量：

$$
\boxed{
\phi_b=\frac{D_P\phi_P}{D_P+\gamma d_{Pb}},
\qquad
J_n=G_b\phi_P,
\qquad
G_b=\frac{D_P\gamma}{D_P+\gamma d_{Pb}}
}.
\tag{5.307}
$$

因此只需在式（5.295）的 $G^{\mathrm{ext}}_{g,P}$ 中加入 $A_bG_b$；瞬态计算中这一项同样进入对角元。真空 Marshak 条件取 $\gamma=1/2$，理想反射取 $\gamma=0$。若直接给定 Dirichlet 值 $\phi_b=\bar\phi_b$，则边界对 $a_P$ 的贡献为 $A_bD_P/d_{Pb}$，右端增加 $A_bD_P\bar\phi_b/d_{Pb}$。

若 Marshak 边界给定独立入射偏流 $\bar J^-$，由式（5.305）的 $J^-=\phi_b/4-J_n/2$ 可得 $J_n=\phi_b/2-2\bar J^-$。与两点扩散通量 $J_n=\frac{D_P}{d_{Pb}}(\phi_P-\phi_b)$ 联立消去边界通量 $\phi_b=\dfrac{2D_P\phi_P+4d_{Pb}\bar J^-}{2D_P+d_{Pb}}$，得

$$
\boxed{
J_n=G_b\phi_P-H_b\bar J^-,
\qquad
G_b=\frac{D_P}{2D_P+d_{Pb}},
\qquad
H_b=\frac{4D_P}{2D_P+d_{Pb}}
},
\tag{5.308}
$$

这里 $D_P$ 的量纲为长度，$G_b$ 和 $H_b$ 均无量纲，而 $\bar J^-$ 与 $J_n$ 的量纲相同；作为自洽检验，当内部为均匀各向同性通量 $\phi_P=\phi_0$ 且边界给定对应入射流 $\bar J^-=\phi_0/4$ 时，上式严格给出 $J_n=0$。代入式（5.295）时，$A_bG_b$ 进入 $G^{\mathrm{ext}}_{g,P}$；把 $J_n$ 留在控制体平衡左端时，独立入射源使右端增加 $A_bH_b\bar J^-$。一般 Robin 入射模型应重新推导相应系数，不能不加区分地沿用这组 Marshak 系数。

材料内部界面则要求标量通量和法向净流连续，式（5.294）已经自动实现这两点。若采用非匹配网格、间断有限元或不同物理模型耦合，应通过共同界面通量或 mortar 条件保证守恒。扩散—输运耦合界面还需要保持角矩或偏流的一致映射，不能把标量通量相等当作唯一条件。

**验证算例：Marshak 真空/入射偏流边界与燃料单栅元反射边界对比（`diffusion_marshak`、`incident_current`、`pincell_*`）**

1. **扩散 Marshak 真空与非零入射偏流固定源检验（`diffusion_marshak` 与 `incident_current`）**
   - **算例描述与结果**：在一维等效平板 $[0,1]$ 上分别施加右端 Marshak 真空边界（$J^-=0,\ \gamma=1/2$，式 5.307）及左端非零入射偏流边界（$\bar J^-=0.5$，专项校验式 5.308 中 $H_b=4D_P/(2D_P+d_{Pb})$ 的因子 $4$），与双曲函数解析解 $\phi(x)=A\cosh x+B\sinh x$ 对比。如图5.53—5.54所示，两者标量通量相对 $L_2$ 误差分别仅为 **$1.154\times10^{-4}$** 与 **$4.139\times10^{-5}$**，全局粒子数守恒残差 $\le 1.20\times10^{-12}$。
2. **二维压水堆圆形燃料单栅元（`pincell_s8` / `pincell_s8_white` / `pincell_diffusion`）**
   - **算例描述与结果**：节距 $1.26\ \mathrm{cm}$ 的轻水慢化剂方栅元中心置半径 $0.41\ \mathrm{cm}$ 的圆形 $\mathrm{UO_2}$ 燃料棒（$24\times24$ 网格，两群截面含 $P_1$ 线性各向异性散射），四周施加边界反射条件对比三种模型：镜面反射 $S_8$（式 5.303）给出 $k_{\mathrm{eff}}=\mathbf{1.268729}$（伴随对偶 $|k^\dagger-k|=4.23\times10^{-9}$，中子代时间 $\Lambda_{\mathrm{eff}}=3.020\times10^{-5}\ \mathrm{s}$）；白反射 $S_8$（式 5.304）给出 $k_{\mathrm{eff}}=\mathbf{1.268309}$（较镜面反射低 $42.0\ \mathrm{pcm}$，反映边界入射角各向同性化效应）；而采用同套截面的多群扩散近似给出 $k_{\mathrm{eff}}=\mathbf{1.280233}$，**显著高估 $+1150.4\ \mathrm{pcm}$**——物理原因是低阶 $P_1$ 扩散低估了强吸收燃料棒内部的热中子自屏凹陷，从而高估了燃料棒裂变率，这从定量上印证了第6.1.4节关于强非均匀栅元必须采用输运模型的结论。

![扩散方程 Marshak 真空边界固定源通量剖面与解析解对比](../validation/figures/neutron_diffusion_marshak.svg)

**图5.53** 二维扩散方程 Marshak 真空边界（式 5.307）标量通量剖面与解析解对比（相对 $L_2$ 误差 $1.15\times10^{-4}$）。

![扩散方程 Marshak 非零入射偏流边界通量剖面与解析解对比](../validation/figures/neutron_incident_current.svg)

**图5.54** 二维扩散方程 Marshak 非零入射偏流边界（$\bar J^-=0.5$，式 5.308）数值解与解析解对比（相对 $L_2$ 误差 $4.14\times10^{-5}$）。

### 6.4.4 边界检查的守恒标准

边界条件实现后，至少进行以下检查：

1. 无裂变和外源、无吸收、全反射且截面恒定时，总中子数应保持不变；
2. 真空边界只有入射方向被置零，出射方向仍可携带泄漏；
3. 稳态固定源问题中，外源与裂变产生率及入射输入之和应等于吸收与出射泄漏之和；
4. 交换单元属主与邻接单元后，内部界面通量只改变符号；
5. 扩散系数跨越几个数量级时，界面通量仍连续且解不依赖单元中心距离的人为选取；
6. 全反射本征值问题若缺少吸收和泄漏，可能出现零空间或不唯一性，应检查物理模型和矩阵可解性。

## 6.5 源项、线性系统与 $k_{\mathrm{eff}}$ 迭代

### 6.5.1 源项的组装

有限体积法对源项做单元体积分：右端贡献为“单元体积 × 单元内源强”。多群扩散的群源为

$$
\boxed{
S_{g,P}=\sum_{g'\ne g}\Sigma_{s,g'\to g,P}\phi_{g',P}
+\frac{\chi_{g,P}}{k_{\mathrm{eff}}}
\sum_{g'=1}^{G}\nu\Sigma_{f,g',P}\phi_{g',P}
+Q_{g,P}
}.
\tag{5.309}
$$

$S_N$ 方程的方向源由单元的角矩构造。各向同性裂变与外源、至多线性各向异性的散射给出

$$
q_{g,m,P}=\frac1{4\pi}\sum_{g'=1}^{G}
\left[\Sigma_{s,0,g'\to g}\phi_{g',P}
+3\Sigma_{s,1,g'\to g}\,\boldsymbol\Omega_m\cdot\mathbf J_{g',P}\right]
+\frac{\chi_g}{4\pi k_{\mathrm{eff}}}\sum_{g'}\nu\Sigma_{f,g'}\phi_{g',P}
+Q_{g,m,P}.
\tag{5.310}
$$

组装时注意四点：

- **$4\pi$ 因子**：$\phi=\sum_mw_m\psi_m$ 与 $\sum_mw_m=4\pi$ 决定了各向同性源要除以 $4\pi$；漏除或重复除都会使 $k_{\mathrm{eff}}$ 严重错误。
- **散射矩阵下标**：$\Sigma_{s,g'\to g}$ 的行是目标群 $g$，列是来源群 $g'$（本项目按 `scattering[g*G + g']` 存储）。
- **群内散射**：扩散方程中群内散射已并入移除截面 $\Sigma_{r,g}$，不再出现在源里；$S_N$ 方程左端用总截面 $\Sigma_{t,g}$，群内散射保留在源里。
- **缓发源**：稳态本征值计算用总裂变产额；瞬态把瞬发部分乘 $(1-\beta)$，缓发部分由先驱核给出（第6.3节）。

若全部群同时组装，群间散射和裂变产生进入矩阵的非对角块；若按群 Gauss–Seidel 迭代，则这些项用最新可得的通量放入右端。热群中向上散射使群矩阵不再能按能量单向扫过，必须迭代或联立求解。

### 6.5.2 固定源方程和输运扫描

冻结散射、裂变和边界耦合源后，每个群—方向或每个扩散群都可写成稀疏线性系统

$$
\boxed{
\mathsf T_{g,m}\boldsymbol\psi_{g,m}=\mathbf q_{g,m}
\quad\text{或}\quad
\mathsf T_g\boldsymbol\phi_g=\mathbf q_g
}.
\tag{5.311}
$$

$\mathsf T_{g,m}$ 包含对流、总碰撞和时间存储，$\mathsf T_g$ 包含扩散、移除和时间存储。求解方法可按问题结构选择：

- **输运扫描**（第6.2.3节）：适合上游依赖图无环的 $S_N$ 系统，逐单元求解，内存开销小；
- **稀疏直接求解**：适合中小规模多群扩散或需要反复使用同一矩阵的情况，可用 LU/Cholesky 分解并复用因子；
- **Krylov 迭代**：非对称迎风或群耦合系统可用 GMRES、BiCGStab；对称正定扩散系统可用共轭梯度；
- **多重网格预条件**：椭圆扩散系统可用几何或代数多重网格，Krylov 方法负责处理非对称和群间耦合。

内迭代容差应明显小于外层源迭代或本征值迭代的当前误差，否则代数误差会限制物理残差。反过来，在外迭代刚开始时把每个线性系统解到机器精度通常浪费时间，可使用随外残差下降而收紧的容差策略，并在最后检查真实方程残差。

### 6.5.3 散射源迭代与多群迭代

把式（5.271）的散射和裂变源放在上一轮，可写成

$$
\boxed{
\mathsf T\boldsymbol\Psi^{(r+1/2)}
=\mathsf S\boldsymbol\Psi^{(r)}
+\frac1{k_{\mathrm{eff}}}\mathsf F\boldsymbol\Psi^{(r)}
+\mathbf q
}.
\tag{5.312}
$$

每次用扫描或线性求解得到新的角通量，再更新散射矩和裂变源，称为源迭代。纯散射单群问题中，其收敛速度通常随散射比 $c=\Sigma_s/\Sigma_t$ 接近 1 而恶化；在光学厚、强散射介质中，未加速源迭代可能极慢。

多群扩散也可按“快群到热群”的顺序求解。若只有向下散射，群方程具有单向依赖；存在向上散射时，需要在群间反复迭代或求解完整块矩阵。群内迭代、群间散射迭代、角通量源迭代和裂变外迭代应在日志中区分，否则无法判断收敛瓶颈。

### 6.5.4 $k$ 本征值的幂迭代

幂迭代是确定性临界计算最常用的外层算法。给定正的非零初始通量和 $k^{(0)}$，第 $l$ 次迭代求解

$$
\boxed{
\mathsf A\mathbf x^{(l+1)}
=\frac1{k^{(l)}}\mathsf F\mathbf x^{(l)}
}.
\tag{5.313}
$$

令 $\mathcal P_l$ 表示与 $\mathbf x^{(l)}$ 对应的体积积分裂变中子产生率，则更新公式为

$$
\boxed{
k^{(l+1)}=k^{(l)}\frac{\mathcal P_{l+1}}{\mathcal P_l},
\qquad
\mathcal P_l=\sum_{P,g}V_P\nu\Sigma_{f,g,P}\phi_{g,P}^{(l)}
}.
\tag{5.314}
$$

也可以在角度—能量—空间积分意义下写 $\mathcal P_l=\mathbf w^T\mathsf F\mathbf x^{(l)}$。此时 $\mathbf w$ 必须包含体积、方向权重并正确处理 $\chi_g$ 的归一化；对完整 $S_N$ 未知量直接重复累加裂变源而不做方向积分，会多出 $4\pi$ 因子。每次更新后可按 $\mathcal P_{l+1}$ 或总功率重新归一化通量，避免数值过大或过小，归一化不改变本征值。

典型收敛指标包括

$$
\boxed{
\eta_k=\frac{|k^{(l+1)}-k^{(l)}|}{k^{(l+1)}},
\qquad
\eta_R=\frac{\left\|\mathsf A\mathbf x-k^{-1}\mathsf F\mathbf x\right\|_2}
{\left\|k^{-1}\mathsf F\mathbf x\right\|_2+\varepsilon},
\qquad
\eta_x=\left\|\widetilde{\mathbf x}^{(l+1)}-\widetilde{\mathbf x}^{(l)}\right\|_\infty
},
\tag{5.315}
$$

其中 $\widetilde{\mathbf x}$ 是同一规则归一化后的通量。只看 $k$ 的稳定并不充分：在优势比接近 1 时，$k$ 可能先趋于稳定，而裂变源空间分布仍在缓慢漂移。应同时检查本征残差和通量/功率分布。

若 $\mathsf A^{-1}\mathsf F$ 的最大两个特征值模满足 $|\lambda_1|>|\lambda_2|$，幂迭代误差渐近按 $|\lambda_2/\lambda_1|^l$ 衰减。该比值称为优势比（$\mathrm{DR}=|k_1/k_0|$），越接近 1 收敛越慢，同时也反映大型堆芯出现空间功率倾斜或氙振荡的敏感性。可采用 Chebyshev 加速、Wielandt 移位、Anderson 加速、Krylov/Arnoldi 子空间本征求解器或 Jacobian-free Newton–Krylov；其中 Arnoldi 或子空间迭代还能同时求出高阶空间本征模态 $(k_m,\boldsymbol\Phi_m)$，直接给出优势比与高阶谐波分布，实现时需保证基波正通量和全局裂变平衡。

### 6.5.5 扩散合成加速与一致离散

扩散合成加速（DSA）用低阶扩散问题修正输运源迭代的长波误差。其抽象步骤为

$$
\boxed{
\mathsf A_D\,\delta\boldsymbol\phi
=\mathsf S_D\left(\boldsymbol\phi^{(r+1/2)}-\boldsymbol\phi^{(r)}\right),
\qquad
\boldsymbol\Psi^{(r+1)}
=\boldsymbol\Psi^{(r+1/2)}+\mathsf L^\dagger\delta\boldsymbol\phi
},
\tag{5.316}
$$

$\mathsf A_D$ 是低阶扩散算子，$\mathsf L^\dagger$ 把标量修正提升为角通量或角矩修正。DSA 只加速迭代，不应改变最终的高阶离散方程。

低阶算子与高阶对流离散之间的一致性十分重要。直接套用连续 $P_1$ 扩散系数，而高阶部分采用菱形差分、间断有限元或特殊边界处理，可能导致加速失效甚至发散。经典理论见 [Alcouffe 的 DSA 方法](https://doi.org/10.13182/NSE77-1)和 [Adams–Larsen 的迭代方法综述](https://doi.org/10.1016/S0149-1970(01)00023-3)。实现时应分别验证固定源散射迭代、DSA 修正、反射边界和粗网格强散射极限。收敛因子的推导见第6.6.3节。

## 6.6 稳定性、正性与迭代收敛分析

中子问题的“稳定”包含三层含义：空间格式是否产生非物理负值，时间推进是否放大误差，迭代是否收敛以及收敛多快。

### 6.6.1 空间格式的正性与有界性

**一阶迎风是 M 矩阵格式。** 由式（5.284），非对角元 $-a_N\le0$，对角元 $a_P>0$。再利用几何守恒式（5.280），对内部单元有

$$
a_{P,g,m}-\sum_{N}a_{N,g,m}
=V_P\Sigma_{t,g,P}
+\sum_fA_f\left[\max(\mu_{m,f},0)-\max(-\mu_{m,f},0)\right]
=V_P\Sigma_{t,g,P}\ge0 .
\tag{5.317}
$$

即矩阵按行对角占优；当 $\Sigma_t>0$ 或单元邻接入流边界时严格占优。因此只要源和入流非负，解必然非负。$\Sigma_t=0$ 的真空单元仍然可解，因为出射面保证 $a_P>0$。各能群的扩散矩阵（5.295）同样是对称 M 矩阵。

**菱形差分的正性条件。** 由式（5.287），无源时

$$
\psi_{\mathrm{out}}=\frac{1-\tau/2}{1+\tau/2}\,\psi_{\mathrm{in}},
\qquad
\tau=\frac{\Sigma_th}{|\mu|},
\tag{5.318}
$$

因此要求 $\tau\le2$。$|\mu|$ 越小（方向越掠射），等效光学厚度越大，即使网格不粗也可能出现负值。解决办法是加密、换用正性格式或使用守恒的负通量修正。

**射线效应不是空间误差。** 离散方向数有限时，局部源产生的通量会沿少数几个方向集中成条纹。加密空间网格反而使条纹更清晰，必须提高角度求积阶数或采用首次碰撞源等处理。

### 6.6.2 时间步的稳定性与精度

**显式格式受飞行速度限制。** 例如三维直角网格一阶显式迎风要求

$$
v_g\Delta t\left(\frac{|\Omega_{mx}|}{\Delta x}
+\frac{|\Omega_{my}|}{\Delta y}
+\frac{|\Omega_{mz}|}{\Delta z}\right)\le1 .
\tag{5.319}
$$

热中子 $v\sim10^5\ \mathrm{cm/s}$、快中子 $v\sim10^9\ \mathrm{cm/s}$，对厘米级网格给出的 $\Delta t$ 为 $10^{-5}\sim10^{-9}\ \mathrm s$，所以反应堆瞬态一般采用隐式格式。

**隐式格式的放大因子。** 把系统分解为模态 $y'=\lambda y$，单步放大因子 $R(z)$、$z=\lambda\Delta t$ 为

$$
R_{\mathrm{BE}}(z)=\frac1{1-z},
\qquad
R_{\mathrm{CN}}(z)=\frac{1+z/2}{1-z/2}.
\tag{5.320}
$$

![后向 Euler、Crank-Nicolson 与精确放大因子](figures/chap6/nfvm-06-time-amplification.svg)

**图6.6-1** 衰减模态的单步放大因子。后向 Euler 对刚性模态单调衰减；Crank–Nicolson 在 $z<-2$ 时放大因子为负，数值解正负交替。

两种格式对衰减模态都无条件稳定（$|R|<1$），但稳定不等于准确：

- 反应堆方程极其刚性：瞬发模态的时间尺度约为 $\Lambda/(\beta-\rho)$，可小到 $10^{-4}\ \mathrm s$ 以下，缓发模态为秒到分钟级。
- CN 在大步长下对瞬发模态产生不衰减的振荡，常在阶跃扰动后的最初几步观察到。
- 当反应性为正且模态增长（$z>0$）时，后向 Euler 的分母 $1-z$ 可能接近零。瞬发超临界（$\rho>\beta$）时必须保证 $\Delta t\ll\Lambda/(\rho-\beta)$。

因此任何瞬态结果都应做时间步减半试验，比较总功率、峰值功率及其时刻和先驱核总量。完整空间—时间求解与点堆/改进准静态近似也不能在不核对定义的情况下混用同一组动力学参数。

### 6.6.3 源迭代的 Fourier 分析与 DSA

取无限均匀介质、单群、各向同性散射、平板几何，以 $\Sigma_t$ 为长度单位。设第 $r$ 次迭代的标量通量误差为单一波数模态 $\varepsilon^{(r)}=E^{(r)}e^{i\lambda x}$。角通量误差满足

$$
\mu\frac{\partial\varepsilon_\psi}{\partial x}+\varepsilon_\psi=\frac c2\,\varepsilon^{(r)},
\qquad c=\frac{\Sigma_s}{\Sigma_t},
$$

解出 $\varepsilon_\psi=\dfrac{cE^{(r)}e^{i\lambda x}}{2(1+i\lambda\mu)}$，对 $\mu\in[-1,1]$ 积分得

$$
E^{(r+1)}=\omega(\lambda)E^{(r)},
\qquad
\omega_{\mathrm{SI}}(\lambda)=c\,\frac{\arctan\lambda}{\lambda}.
\tag{5.321}
$$

谱半径为 $\rho_{\mathrm{SI}}=\max_\lambda\omega=c$，由 $\lambda\to0$ 的**长波误差**达到。强散射（$c\to1$）且光学厚的问题几乎不收敛。

长波误差恰好是扩散近似最准确的部分。DSA 在每次扫描后解一个扩散方程来估计剩余误差，同样的 Fourier 分析给出

$$
\omega_{\mathrm{DSA}}(\lambda)=c\,
\frac{\left|\dfrac{\arctan\lambda}{\lambda}\left(1+\dfrac{\lambda^2}{3}\right)-1\right|}
{1-c+\lambda^2/3},
\qquad
\rho_{\mathrm{DSA}}\le0.2247c .
\tag{5.322}
$$

![源迭代与 DSA 的误差放大因子随波数的变化](figures/chap6/nfvm-07-source-iteration-spectrum.svg)

**图6.6-2** 源迭代与扩散综合加速的误差放大因子。DSA 消除长波误差，最大放大因子从接近1降到0.23以下。

这一结论的前提是扩散算子与输运离散**一致**。本项目用单元中心扩散算子加速迎风 $S_N$，两者并非严格一致，并在修正量过大时做阻尼；实际加速比依问题而定（Reed 问题中源迭代由135次降到73次），且 DSA 仅在一阶迎风下启用，MUSCL 计算不使用。

### 6.6.4 幂迭代的收敛速度

幂迭代误差按优势比 $\mathrm{DR}=|k_1/k_0|$ 的幂次衰减，误差降低 $10^{-m}$ 约需 $m/\log_{10}(1/\mathrm{DR})$ 次外迭代。$\mathrm{DR}=0.97$ 时每降低一个数量级约需 76 次；大型热堆松耦合，$\mathrm{DR}$ 常非常接近1。加速方法见第6.5.4节。

## 6.7 通量、$k_{\mathrm{eff}}$ 与其他重要物理量

### 6.7.1 反应性、反应率和功率归一化

求得基波本征值后，反应性定义为

$$
\boxed{
\rho=\frac{k_{\mathrm{eff}}-1}{k_{\mathrm{eff}}}=1-\frac1{k_{\mathrm{eff}}}
}.
\tag{5.323}
$$

$\rho>0$、$=0$ 和 $<0$ 分别对应超临界、临界和次临界。$1\ \mathrm{pcm}=10^{-5}$ 的反应性单位；以 $\beta_{\mathrm{eff}}$ 为单位时，$\rho[\$]=\rho/\beta_{\mathrm{eff}}$。文献也常把 $10^5(k-k_{\mathrm{ref}})$ 简称为“pcm 本征值差”，它与严格的反应性差 $10^5(1/k_{\mathrm{ref}}-1/k)$ 略有区别，报告时应注明采用哪一种。

区域 $V_j$ 内反应 $x$ 的反应率和由裂变能量释放决定的功率为

$$
\boxed{
R_{x,j}=\int_{V_j}\!\int_0^\infty\Sigma_x(\mathbf r,E)
\phi(\mathbf r,E)\,\mathrm dE\,\mathrm dV,
\qquad
P_{\mathrm{th}}=\int_V\!\int_0^\infty
\kappa(E)\Sigma_f(\mathbf r,E)\phi(\mathbf r,E)\,\mathrm dE\,\mathrm dV
},
\tag{5.324}
$$

$\kappa$ 是每次裂变可沉积的能量，单位可为 J；若核数据库直接提供 $\kappa\Sigma_f$ 或发热截面，应优先保持同一数据来源和群结构。裂变功率不是所有中子吸收发热，也不应把 $\nu\Sigma_f$ 错当成 $\Sigma_f$。

本征函数幅值是任意的。给定目标总功率 $P_{\mathrm{target}}$ 后，通量归一化因子为

$$
\boxed{
c_P=\frac{P_{\mathrm{target}}}{P_{\mathrm{th}}},
\qquad
\boldsymbol\Phi\leftarrow c_P\boldsymbol\Phi,
\qquad
P_j=\frac{P_{\mathrm{target}}P_{\mathrm{th},j}}{P_{\mathrm{th}}}
}.
\tag{5.325}
$$

$k_{\mathrm{eff}}$ 和相对通量形状不因该缩放改变。若只需平均值为 1 的棒功率，可使用 $p_j=N_{\mathrm{pin}}P_{\mathrm{th},j}/\sum_{\ell=1}^{N_{\mathrm{pin}}}P_{\mathrm{th},\ell}$。燃耗、热工水力或探测器响应若依赖绝对通量，必须在后处理前完成一致的功率归一化。

### 6.7.2 泄漏平衡、功率误差和收敛判据

对收敛后的无外源本征解，可独立计算裂变产生率 $\mathcal P_f$、吸收率 $\mathcal A$ 和外表面净流出率 $\mathcal L$，并检查

$$
\boxed{
\varepsilon_B=\frac{\mathcal P_f}{k_{\mathrm{eff}}}-\mathcal A-\mathcal L,
\qquad
k_{\mathrm{balance}}=\frac{\mathcal P_f}{\mathcal A+\mathcal L}
}.
\tag{5.326}
$$

$\varepsilon_B$ 相对于 $\mathcal P_f/k_{\mathrm{eff}}$ 的大小以及 $k_{\mathrm{balance}}$ 与幂迭代本征值的差异，能发现边界通量符号、角度权重、散射矩阵方向和漏装源项等错误。固定外源问题还应把外源率和独立入射率写入平衡，不能把此时得到的比值直接当作 $k_{\mathrm{eff}}$。

C5G7 等基准常同时报告最大/最小棒功率、组件功率以及全部分布的误差。令第 $j$ 根燃料棒的相对百分误差为 $e_j=100(p_j-p_j^{\mathrm{ref}})/p_j^{\mathrm{ref}}$，可定义

$$
\boxed{
\mathrm{AVG}=\frac1N\sum_{j=1}^{N}|e_j|,
\qquad
\mathrm{RMS}=\sqrt{\frac1N\sum_{j=1}^{N}e_j^2},
\qquad
\mathrm{MRE}=100\frac{\sum_j|p_j-p_j^{\mathrm{ref}}|}
{\sum_jp_j^{\mathrm{ref}}}
}.
\tag{5.327}
$$

AVG 和 RMS 给每根棒相同权重，MRE 按参考功率加权总偏差。Monte Carlo 参考值还含统计不确定度，确定性结果与参考值的差不能简单全部解释为确定性离散误差；比较时应同时给出参考值版本、置信区间和本方网格/角度/群结构。

### 6.7.3 伴随通量、有效缓发份额和中子代时间

伴随通量描述不同位置和能量的中子对链式反应或目标响应的重要性。与式（5.278）对应的离散伴随本征问题为

$$
\boxed{
\mathsf A^T\boldsymbol\Phi^\dagger
=\frac1{k_{\mathrm{eff}}}\mathsf F^T\boldsymbol\Phi^\dagger
}.
\tag{5.328}
$$

对非对称 FVM/$S_N$ 离散，直接转置实际离散矩阵通常比“仅把连续方程中的对流项改号再重新离散”更可靠，因为后者还需保证数值边界和权重构成真正的代数伴随。

令 $\mathsf F_{d,i}$ 为第 $i$ 组缓发中子产生算子，$\mathsf M_v$ 为 $1/v$ 加权矩阵，常用的伴随加权动力学参数为

$$
\boxed{
\beta_{\mathrm{eff},i}
=\frac{(\boldsymbol\Phi^\dagger)^T\mathsf F_{d,i}\boldsymbol\Phi}
{(\boldsymbol\Phi^\dagger)^T\mathsf F\boldsymbol\Phi},
\qquad
\beta_{\mathrm{eff}}=\sum_i\beta_{\mathrm{eff},i},
\qquad
\Lambda_{\mathrm{eff}}
=\frac{(\boldsymbol\Phi^\dagger)^T\mathsf M_v\boldsymbol\Phi}
{(\boldsymbol\Phi^\dagger)^T\mathsf F\boldsymbol\Phi}
}.
\tag{5.329}
$$

这里的内积必须包含与正问题一致的体积、能量群和方向权重。$\beta_{\mathrm{eff}}$ 不同于未经伴随加权的总缓发份额；反射层、不同能谱和局部吸收会显著改变中子重要性。$\Lambda_{\mathrm{eff}}$ 是点堆方程约定下的中子代时间，常见关系为瞬发寿命 $\ell=k_{\mathrm{eff}}\Lambda_{\mathrm{eff}}$。不同程序可能把 $k$ 因子放在不同的 tally 定义中，比较输出时应核对实际公式，而不只核对参数名称。[OpenMC 动力学参数文档](https://docs.openmc.org/en/stable/usersguide/kinetics.html)说明了迭代裂变概率法及其实现约定。

小扰动下，若 $\mathsf A$ 和 $\mathsf F$ 分别变为 $\mathsf A+\delta\mathsf A$、$\mathsf F+\delta\mathsf F$，一阶微扰给出

$$
\boxed{
\frac{\delta k}{k}
\approx
\frac{(\boldsymbol\Phi^\dagger)^T
(\delta\mathsf F-k\,\delta\mathsf A)\boldsymbol\Phi}
{(\boldsymbol\Phi^\dagger)^T\mathsf F\boldsymbol\Phi}
}.
\tag{5.330}
$$

该式可用于材料截面微扰和控制棒价值估计。大扰动或局部强扰动会改变通量形状，一阶近似不再可靠，应重新求解扰动后的本征问题或使用精确广义微扰方法。

**验证算例：二维两群高阶空间本征模、精确伴随动力学与一阶微扰（`modes_base` 与 `modes_perturbed`）**

- **算例描述**：在 $32\times32$ 均匀两群正方形堆芯上，利用子空间 Rayleigh–Ritz 法同时提取前 4 阶空间本征模 $(1,1)$、$(2,1)$、$(1,2)$、$(2,2)$，求解离散转置伴随通量（式 5.328）以计算伴随加权 $\beta_{\mathrm{eff}}$ 与 $\Lambda_{\mathrm{eff}}$（式 5.329），并在中心区 $[0.25,0.75]^2$ 施加热群吸收微扰 $\delta\Sigma_{a,2}=+0.01$，将式（5.330）一阶微扰预测与直接重算扰动堆芯结果对比。
- **结果与分析**：前 4 阶本征值与精确离散解析值全部吻合至 **$5.3\times10^{-15}$** 以内（见下表，第 4 阶 $(2,2)$ 棋盘谐波云图见图5.55）；伴随对偶性 $|k^\dagger-k_0|=0.00$；伴随加权动力学参数 $\beta_{\mathrm{eff}}=0.0026784261$、$\Lambda_{\mathrm{eff}}=2.666496\times10^{-7}\ \mathrm{s}$ 与解析值 10 位有效数字完全一致；一阶微扰给出 $\delta k/k=-3.9339\times10^{-4}$，与直接扰动求解结果 $-3.9315\times10^{-4}$ 仅差 **$0.062\%$**。

| 模态阶次 | 空间谐波 $(m_x,m_y)$ | 数值本征值 $k_m$ | 精确离散值 | $|k$ 误差$|$ | 优势比 $k_m/k_0$ | 模态残差 |
|---:|---|---:|---:|---:|---:|---:|
| 0（基波） | $(1,1)$ | $1.0061060454$ | $1.0061060454$ | $5.33\times10^{-15}$ | $1.000000$ | $4.73\times10^{-15}$ |
| 1 | $(2,1)$ | $0.4323976754$ | $0.4323976754$ | $3.44\times10^{-15}$ | $0.429773$ | $3.95\times10^{-15}$ |
| 2 | $(1,2)$ | $0.4323976754$ | $0.4323976754$ | $3.33\times10^{-16}$ | $0.429773$ | $3.46\times10^{-15}$ |
| 3 | $(2,2)$ | $0.2754957910$ | $0.2754957910$ | $1.22\times10^{-15}$ | $0.273824$ | $5.11\times10^{-11}$ |

![二维两群正方形第 3 阶高阶空间谐波 (2,2) 模态云图](../validation/figures/neutron_modes_harmonic.svg)

**图5.55** 二维两群正方形堆芯由子空间 Rayleigh–Ritz 法求得的第 3 阶 $(2,2)$ 反对称棋盘空间本征模（$k_3=0.275496$，与精确离散本征值差 $1.22\times10^{-15}$）。

### 6.7.4 离散收敛与不确定度

设同一物理量在三级等比加密网格上的值为 $Q_h,Q_{h/2},Q_{h/4}$，可用

$$
\boxed{
p_{\mathrm{obs}}\approx
\frac{\ln\left|(Q_h-Q_{h/2})/(Q_{h/2}-Q_{h/4})\right|}{\ln2}
}
\tag{5.331}
$$

估计渐近收敛阶。该公式要求三级解都进入渐近区，且内迭代误差远小于相邻网格解之差。$S_N$ 计算还要独立细化方向数；瞬态还要独立减小 $\Delta t$。空间、角度、能量群、时间和核数据不确定度不能通过一次“网格无关性”试验全部排除。

推荐把误差分成四层报告：线性求解误差、外迭代误差、离散误差、模型与核数据误差。若采用 Monte Carlo 参考解，还应增加统计误差，并检查其裂变源是否已收敛。[OpenMC 本征值方法文档](https://docs.openmc.org/en/stable/methods/eigenvalue.html)特别强调 $k$ 与裂变源分布的收敛并不等价，这一点同样适用于确定性幂迭代。

## 6.8 经典数值算例

### 6.8.1 解析解、制造解与 Reed 非均匀平板

在编写复杂堆芯求解器之前，应先做以下基础验证：

1. **纯吸收无限介质**：给定入射通量，检验 $\psi(s)=\psi_0e^{-\Sigma_ts}$，检查真空入流、光学厚度和指数衰减；
2. **均匀扩散平板或立方体**：与解析特征值和正弦通量比较，检查扩散系数、移除项和外推边界；
3. **制造解方法（MMS）**：先选定光滑通量，再代回方程生成散射、裂变和外源项，以同时验证空间算子、群耦合和边界实现；
4. **Reed 问题**：使用强吸收、强散射、真空和多材料分区的一维平板，检验空间格式在非光滑解和不同光学厚度区域中的鲁棒性。

Reed 问题源自 W. H. Reed 关于输运差分格式的工作（*Nuclear Science and Engineering*, 1971, [DOI: 10.13182/NSE46-309](https://doi.org/10.13182/NSE46-309)）。它常被用来比较菱形差分、指数格式、迎风格式和高阶 $S_N$ 方法。应使用同一文献版本的材料分区、源强和参考点通量；Reed 问题的参考解本身也可能是高精度数值解，不能笼统称为解析解。

**本项目数值复现与分析（`reed_s8_dsa` vs. `reed_s8_nodsa`）**

- **算例描述**：在长 $8.0\ \mathrm{cm}$（160 轴向网格、左/上下反射、右真空）的一维等效平板上设置经典 Reed 五区强非均匀介质：$[0,2]\ \mathrm{cm}$ 强吸收外源区（$\Sigma_t=\Sigma_a=50, Q=50$）、$[2,3]\ \mathrm{cm}$ 纯强吸收区（$\Sigma_t=\Sigma_a=5$）、$[3,5]\ \mathrm{cm}$ 严格真空腔（$\Sigma_t=0$）、$[5,6]\ \mathrm{cm}$ 强散射外源区（$\Sigma_t=1, \Sigma_s=0.9, Q=1$）与 $[6,8]\ \mathrm{cm}$ 强散射反射区（$\Sigma_t=1, \Sigma_s=0.9$）。采用 $S_8$ 水平对称求积，对比无加速源迭代与扩散综合加速（DSA，式 5.316）。
- **结果与分析**：如图5.56所示，求解器在跨越 5 个数量级的光学厚度突变和严格 $\Sigma_t=0$ 真空区上保持严格非负与光滑穿透；启用 DSA 后，收敛所需源迭代次数由无加速的 **135 次**锐减至 **73 次**（**$1.85\times$ 加速**），而两者的标量通量最大偏差仅 **$9.20\times10^{-11}$**、全局粒子数守恒残差为 **$6.83\times10^{-15}$**，证明了 DSA 仅加速收敛而不改变高阶输运不动点解。

![Reed 五区多材料问题 S8 输运与 DSA 加速通量分布](../validation/figures/neutron_reed.svg)

**图5.56** Reed 五区多材料固定源问题 $S_8$ 输运通量分布与 DSA 加速对比：跨强吸收区、严格真空腔和强散射区无振荡求解，DSA 将源迭代次数从 135 次降至 73 次且与无加速解吻合至 $9.20\times10^{-11}$。

### 6.8.2 IAEA 2D/3D PWR 与 Takeda 三维堆芯

**IAEA 2D PWR** 是两群、多材料区的经典稳态扩散算例，含控制棒和水反射层造成的强局部扰动。它适合检验：

- 多群移除、向下散射和裂变矩阵的组装；
- 材料界面的调和扩散导纳；
- 幂迭代和组件功率归一化；
- 细网 FDM/FVM 与粗网高阶或节点法的误差。

常用细网参考值为 $k_{\mathrm{eff}}=1.029585$，可参见 [Kromar 的 IAEA 基准计算报告](https://inis.iaea.org/records/xpmrb-n9d92/files/25044526.pdf)。该数值属于特定二维两群扩散模型，不是连续能量输运的“真实值”。三维 IAEA、Biblis 等相关算例的几何和边界不能由二维名称推断，必须使用对应说明书。

**Takeda 基准**包含小型三维非均匀堆芯及控制棒工况，适合比较三维扩散、$P_N$、$S_N$、节点输运和 Monte Carlo 的 $k_{\mathrm{eff}}$、控制棒价值与区域通量。其核心价值是揭示三维扩散近似与输运近似之间的差别，而不是只验证二维模板向三维复制是否正确。问题书可追溯到 Takeda 等的 NEACRP-L-330；[三维输运结果汇总](https://inis.iaea.org/records/32nwz-06137/files/22085401.pdf?download=1)给出了不同程序和方法的比较。

[Argonne Benchmark Problem Book](https://rsicc.ornl.gov/codes/mis/mis0/mis-004.html)及 ANL-7416 各补编是 IAEA 以及后文 TWIGL、LRA 等经典问题的重要原始来源。复现时应引用具体题号和补编，而不是只写“IAEA 题”或“LRA 题”；Takeda 问题则应引用其独立的 NEACRP 报告。

**本项目 IAEA 2D 基准复现与分析（`iaea2d_5cm`、`iaea2d_5cm_perturbed`、`iaea2d_2p5cm`）**

- **算例描述**：严格按 ANL-7416 11-A2 规范建立 $1/4$ 压水堆芯两群扩散模型（轴向几何曲率 $B_z^2=0.8\times10^{-4}\ \mathrm{cm^{-2}}$），包含两类富集度燃料区（`fuel1`/`fuel2`）、4 处插入控制棒组件（`fuel2_rod`）及外围轻水反射层（`reflector`），内侧对称零流、外侧 Marshak 真空边界；分别在 $h=5.0\ \mathrm{cm}$（964 单元）与 $h=2.5\ \mathrm{cm}$（3,856 单元）两套网格上求解基波、前 4 阶高阶模态、精确伴随、6 组缓发动力学参数及中心控制棒（`rod_00`）吸收微扰 $\delta\Sigma_{a,2}=-0.002$。
- **结果与分析**：如图5.57—5.58所示：
  - **本征值与 Richardson 外推**：$5.0\ \mathrm{cm}$ 粗网得 $k_{\mathrm{eff}}=1.029240$（相对文献参考 $1.029585$ 差 $-34.5\ \mathrm{pcm}$）；加密至 $2.5\ \mathrm{cm}$ 后收敛至 **$k_{\mathrm{eff}}=1.029434$**（差 $-15.1\ \mathrm{pcm}$，粒子平衡 $2.84\times10^{-15}$，功率峰因子 $F_q=1.5445$）；按二阶精度做 Richardson 外推得 **$k_{\mathrm{Rich}}=1.029499$**，与文献参考值仅差 **$-8.6\ \mathrm{pcm}$**。
  - **高优势比与伴随微扰**：大型压水堆芯的第一阶反对称高阶本征模（图5.58）给出极高的优势比 **$\mathrm{DR}=0.9731$**，这直接解释了常规幂迭代需要近 480 步外迭代才能完全消除高阶误差，并揭示了大型热堆对空间功率倾斜和氙振荡的内在敏感性；此外，$|k^\dagger-k_{\mathrm{eff}}|=4.05\times10^{-12}$，6 组伴随加权参数 $\beta_{\mathrm{eff}}=0.006490$、$\Lambda_{\mathrm{eff}}=5.665\times10^{-5}\ \mathrm{s}$，中心控制棒一阶微扰价值 $+7.06\ \mathrm{pcm}$ 与直接重算 $+7.26\ \mathrm{pcm}$ 仅差 $2.88\%$。

![IAEA 2D 两群堆芯基准功率分布与误差检验](../validation/figures/neutron_iaea2d_power.svg)

**图5.57** IAEA 2D 两群四分之一堆芯基准功率密度分布（$2.5\ \mathrm{cm}$ 网格下 $k_{\mathrm{eff}}=1.029434$，Richardson 外推值 $1.029499$ 与文献参考 $1.029585$ 仅差 $-8.6\ \mathrm{pcm}$）。

![IAEA 2D 堆芯第一阶高阶本征模分布](../validation/figures/neutron_iaea2d_mode1.svg)

**图5.58** 子空间 Rayleigh–Ritz 法求得的 IAEA 2D 堆芯第一阶反对称高阶本征模（优势比 $\mathrm{DR}=0.9731$）。

### 6.8.3 TWIGL 与 LRA 时空动力学问题

**TWIGL 二维种子—包层堆问题**采用两能群和缓发先驱核模型，通过角部种子区热吸收截面的阶跃或斜坡变化激发瞬态。经典斜坡在 $0.2\ \mathrm{s}$ 内完成，常用比较量包括总功率随时间的变化、区域功率和最终渐近形状。它主要检验：

- 初始稳态通量与先驱核平衡；
- 阶跃/斜坡材料数据的准确时间位置；
- 后向 Euler、ADI 或其他隐式格式的时间收敛；
- 每个时间步内空间迭代的容差。

相关节点法研究还表明，零通量边界与真空边界、不同横向泄漏近似以及网格处理会给出不同参考结果。因此，文献中的 TWIGL 初始 $k$ 和功率曲线只有在边界、对称性和扰动定义完全相同时才可比较。

**LRA 二维 BWR 动力学问题**进一步包含控制棒移动、快速功率变化和温度反馈，适合验证通量—先驱核—热反馈耦合。比较内容应包括功率峰值及其到达时刻、温度历程、空间功率/温度分布和时间步内迭代次数。只比较最终功率会遗漏瞬态峰值误差。TWIGL 与 LRA 的规范及大量 FDM、节点法结果均可在上述 ANL 问题书中查找。

**本项目 TWIGL 阶跃与斜坡瞬态复现（`twigl_step` 与 `twigl_ramp`）**

- **算例描述**：按标准 TWIGL 二维 $1/4$ 种子—包层堆芯几何建立 $2\ \mathrm{cm}$ 网格两群扩散模型（左下零流对称、右上零通量外边界，中子速率 $v_1=10^7, v_2=2\times10^5\ \mathrm{cm/s}$，单组缓发先驱核 $\beta=0.0075, \lambda=0.08\ \mathrm{s}^{-1}$），先求初始静态本征值并缩放裂变截面至精确临界，随后在角部种子区 $[24,56]^2\ \mathrm{cm}^2$ 施加 $\delta\Sigma_{a,2}=-0.0035\ \mathrm{cm}^{-1}$ 的正反应性扰动：阶跃工况（$t=0$ 瞬时投入，后向 Euler）与斜坡工况（$0\text{–}0.2\ \mathrm{s}$ 线性投入，二阶 Crank–Nicolson），时间步分别为 $\Delta t=0.002\ \mathrm{s}$ 和 $0.005\ \mathrm{s}$，配合先驱核精确消元推进至 $t=0.5\ \mathrm{s}$。
- **结果与分析**：初始稳态 $k_0=\mathbf{0.913101}$（文献参考 $0.91321$）；瞬态相对功率演进与文献基准逐点对比如下表及图5.59所示，阶跃与斜坡全过程相对偏差均不超过 **$0.05\%$**，精确再现了瞬发中子阶跃跃升（$P/P_0\approx 2.06$）随后转入缓发中子慢周期指数爬坡的典型反应堆动力学两阶段行为。

| 时刻 $t\ (\mathrm{s})$ | 阶跃计算值 | 阶跃文献参考 | 阶跃相对差 | 斜坡计算值 | 斜坡文献参考 | 斜坡相对差 |
|---:|---:|---:|---:|---:|---:|---:|
| $0.1$ | $2.0608$ | $2.061$ | $0.01\%$ | $1.3083$ | $1.309$ | $0.05\%$ |
| $0.2$ | $2.0782$ | $2.078$ | $0.01\%$ | $1.9590$ | $1.960$ | $0.05\%$ |
| $0.3$ | $2.0956$ | $2.095$ | $0.03\%$ | $2.0744$ | $2.074$ | $0.02\%$ |
| $0.4$ | $2.1131$ | $2.113$ | $0.00\%$ | $2.0917$ | $2.092$ | $0.01\%$ |
| $0.5$ | $2.1308$ | $2.131$ | $0.01\%$ | $2.1092$ | $2.109$ | $0.01\%$ |

![TWIGL 两群时空动力学阶跃与斜坡反应性插入功率响应](../validation/figures/neutron_twigl.svg)

**图5.59** TWIGL 两群二维时空扩散动力学基准在阶跃与 $0.2\ \mathrm{s}$ 斜坡反应性扰动下的堆芯相对功率时间响应曲线（与文献参考点最大偏差仅 $0.05\%$）。

### 6.8.4 Kobayashi 真空通道与 dog-leg 问题

Kobayashi 三维固定源问题包含三类几何：带方形空腔的屏蔽体、直空腔通道和折转的 dog-leg 通道。每类都有纯吸收和 50% 散射工况；纯吸收可用数值积分获得高精度参考，散射工况使用 Monte Carlo 参考。[OECD/NEA 原始报告](https://www.oecd-nea.org/upload/docs/application/pdf/2020-01/nsc-doc2000-4.pdf)给出了完整几何、截面、参考点和边界定义。

这组问题特别适合检验：

- 大真空区中的自由飞行和远距离定向泄漏；
- $S_N$ 射线效应、方向求积阶数和不同求积族；
- 强材料—真空界面处的负通量、振荡和角度收敛；
- 固定源扫描、DSA 和三维并行实现；
- 扩散模型的适用范围。

原始规范为兼容部分二阶方法，把“真空”区的总截面设为 $10^{-4}\ \mathrm{cm^{-1}}$，而不是严格零。复现时必须保留这一数值。Kobayashi 报告和后续 Ardra 计算均显示，低阶方向离散可能产生射线效应，而扩散解在空腔通道内会出现根本性错误。比较量应是规定位置和截面的标量通量，而不是把该固定源问题错误地整理成 $k_{\mathrm{eff}}$ 算例。

**本项目二维 Kobayashi 风格 Dog-leg 折线通道屏蔽复现（`dogleg_s4/s8/high_angle/diffusion`）**

- **算例描述**：在 $10\times10\ \mathrm{cm}^2$（$40\times40$ 网格，左下反射、右上真空）$50\%$ 散射屏蔽体（$\Sigma_t=0.1, \Sigma_s=0.05\ \mathrm{cm}^{-1}$）内布置左下角源区 $[0,2]^2$（$Q=1.0$）及三段折转 L 形低密度真空通道（$\Sigma_t=10^{-4}, \Sigma_s=0.5\times10^{-4}\ \mathrm{cm}^{-1}$），对比 $S_4$（12 方向）、$S_8$（40 方向）、高阶积求积 $P_8\times A_{32}$（128 方向）与扩散近似的沿程标量通量。
- **结果与分析**：定量测点汇总如下表，二维云图与出口通道剖面见图5.60—5.61。从 $S_4\to S_8\to 128$ 方向高阶求积，第一直段 $(6,1)$ 处因准直自由飞行穿透得到的通量随方向加密逐步收敛（$0.440\to 0.559\to 0.668$），明显缓解了低阶 $S_4$ 的射线效应；而在扩散近似下，低密度通道中 $D=1/(3\Sigma_{\mathrm{tr}})\approx 3333\ \mathrm{cm}$ 趋于无穷大，使整个通道内的通量被非物理地瞬间抹平（源区严重低估为 $0.735$ vs. 输运 $2.950$，而远端出口 $(9.5,7)$ 反而高估近两倍为 $0.377$ vs. $0.190$），直观展示了扩散近似在空腔屏蔽中的根本失效。

| 模型 / 离散方向数 | 源区 $(1,1)$ | 第一直段 $(6,1)$ | 拐角 $(6,7)$ | 出口 $(9.5,7)$ | 粒子平衡残差 |
|---|---:|---:|---:|---:|---:|
| $S_4$（12 方向） | $2.8611$ | $0.4399$ | $0.2886$ | $0.2437$ | $1.63\times10^{-11}$ |
| $S_8$（40 方向） | $2.9402$ | $0.5593$ | $0.2476$ | $0.2059$ | $1.34\times10^{-11}$ |
| 积求积 $8\times32$（128 方向） | $2.9499$ | $0.6678$ | $0.2323$ | $0.1902$ | $3.36\times10^{-11}$ |
| 扩散近似（空腔失效） | $0.7351$ | $0.3794$ | $0.3774$ | $0.3768$ | $2.94\times10^{-11}$ |

![折线屏蔽通道 S8 高阶方向输运标量通量二维云图](../validation/figures/neutron_dogleg_contour.svg)

**图5.60** 二维 Kobayashi 风格折线真空通道（Dog-leg）屏蔽问题高阶积求积（128 方向）标量通量二维云图，清晰呈现中子束沿三段折转低密度通道的准直穿透与拐角散射衰减。

![折线屏蔽通道出口段 SN 与扩散模型标量通量剖面对比](../validation/figures/neutron_dogleg.svg)

**图5.61** 折线屏蔽通道出口段（$y=7\ \mathrm{cm}$）沿程标量通量对比：$S_4\to S_8\to 128$ 方向逐步消除射线效应，而扩散近似在低密度通道中因 $D\to\infty$ 产生严重失真的平坦通量。

### 6.8.5 C5G7 与 C5G7-TD 高保真输运问题

**C5G7** 是 OECD/NEA 的七群 UO$_2$/MOX 燃料组件输运基准，目标是检验**燃料棒以上不做空间均匀化**的确定性方法。原始模型采用 $17\times17$ 棒格、四种组件构成的四分之一堆芯、水反射层和七群输运修正截面，要求输出本征值、棒功率和组件功率。主要难点是强非均匀性、尖锐通量梯度和高空间—角度分辨率。

[NEA/NSC/DOC(2003)16](https://www.oecd-nea.org/upload/docs/application/pdf/2019-12/nsc-doc2003-16.pdf)给出了原始规格和多群 Monte Carlo 参考解。该报告的表 3 和表 10 分别列出二维 $k_{\mathrm{eff}}=1.186550$、原始三维 $k_{\mathrm{eff}}=1.183810$；表中同时报告的是统计百分误差/置信区间，而不是把这些数字视为无限精度常数。后续文献和三维扩展控制棒问题会使用不同几何、参考计算和数值，不应与上述两个值混用。

建议按以下顺序复现 C5G7：

1. 核对七群截面单位、散射矩阵方向、$\chi_g$ 和材料编号；
2. 在单组件或较粗模型上验证固定源与 $k$ 幂迭代；
3. 分别进行网格和角度收敛试验，再比较 $k$、最大/最小棒功率和组件功率；
4. 使用式（5.327）报告 AVG、RMS、MRE，并注明参考解统计误差；
5. 最后才扩大到全三维、并行加速和多物理耦合。

**C5G7-TD** 在此基础上检验无空间均匀化的时间相关输运，包括 Cartesian/六角几何、中子噪声以及后续带反馈的动力学阶段。[OECD/NEA C5G7-TD 官方页面](https://oecd-nea.org/jcms/pl_32145/deterministic-time-dependent-neutron-transport-benchmark-without-spatial-homogenisation-c5g7-td)说明了各阶段和数据包。复现瞬态时必须指定所选 Phase/Part、数据版本和参考解形成方式；该基准仍在分阶段发展，不能用静态 C5G7 的结果代替瞬态验证。

**本项目棒分辨非均匀微组件演示验证（`lattice_s8`）**

- **算例描述与结果**：作为 C5G7 无空间均匀化棒分辨输运的二维微缩基准，在 $2.52\times2.52\ \mathrm{cm}^2$（$32\times32$ 网格、全反射边界）中直接几何分辨 $2\times2$ 根圆形燃料/毒物棒（半径 $0.41\ \mathrm{cm}$，含两根 $\mathrm{UO_2}$ 棒、一根高吸收强裂变 MOX 棒与一根强热中子毒物棒 $\Sigma_{a,2}=2.10\ \mathrm{cm}^{-1}$），采用两群 $S_8$ + DSA 联合求解基波、高阶模态与伴随通量。如图5.62所示，求解器在仅 7 次外迭代内收敛至 $k_{\mathrm{eff}}=\mathbf{0.697432}$（伴随 $k^\dagger=0.697432$，优势比 $\mathrm{DR}=0.05095$，粒子数平衡 $4.65\times10^{-14}$），清晰刻画出强毒物棒内的深热通量凹陷、MOX 与 $\mathrm{UO_2}$ 棒之间的能谱交界面以及水慢化剂间隙中的热中子峰。

![二维多组件非均匀晶格 S8 中子输运通量分布](../validation/figures/neutron_lattice_sn.svg)

**图5.62** $2\times2$ 棒分辨 $\mathrm{UO_2/MOX}$/毒物非均匀微组件两群 $S_8$ + DSA 热中子标量通量云图（$k_{\mathrm{eff}}=k^\dagger=0.697432$，清晰分辨毒物棒强吸收凹陷与慢化剂热峰）。

### 6.8.6 算例选择对照

| 算例 | 主要模型 | 首要验证目标 | 容易误判之处 |
|---|---|---|---|
| 均匀平板/制造解 | 扩散或单群输运 | 系数、源项、边界和收敛阶 | 把代数收敛当成离散收敛 |
| Reed | 一维多材料固定源输运 | 光学厚度、非光滑解、空间格式 | 混用不同材料分区或参考解版本 |
| IAEA 2D/3D | 多群扩散本征值 | $k$、组件功率、材料界面 | 把扩散参考值当作输运真值 |
| Takeda | 三维多群堆芯 | 三维输运、控制棒价值、伴随 | 只比较 $k$，不比较区域通量 |
| TWIGL | 两群时空扩散动力学 | 阶跃/斜坡、先驱核、时间推进 | 忽略边界定义和时间步内残差 |
| LRA | 两群动力学与反馈 | 功率峰值、热反馈、耦合迭代 | 只比较终态，不比较峰值时刻 |
| Kobayashi | 三维固定源输运 | 真空通道、射线效应、方向收敛 | 使用扩散模型或把空腔严格置零 |
| C5G7 | 七群棒分辨输运 | $k$、棒功率、空间—角度误差 | 混用原始三维与三维扩展参考值 |
| C5G7-TD | 非均匀瞬态输运 | 时间—空间—角度耦合 | 未说明 Phase/Part 和数据版本 |

### 6.8.7 本项目中子扩散与 $S_N$ 输运验证算例索引

本项目在 `cases/validate_neutron.py`（`make validate-neutron`）中构建了涵盖 **28 组算例**的多层级自动化验证矩阵（数据归档于 `validation/neutron_metrics.csv`），全部 28 组均通过粒子数守恒（$\le 3.36\times10^{-11}$）、非负性与参考解校验。各算例详细描述、图表与物理分析已嵌入前述对应章节，汇总索引如下：

| 验证算例族（算例数） | 所在章节与图表 | 检验的核心物理与数值算法 | 关键量化指标 |
|---|---|---|---|
| `attenuation_*` / `sn_critical` / `diffusion_*`（9） | 第6.2.6节（图5.51—5.52） | $S_N$ 一阶迎风 vs. 二阶 MUSCL、单/两群解析扩散本征模 | MUSCL 误差 $7.00\times10^{-4}$（13× 提升）；单群扩散阶 $2.0019$ |
| `diffusion_marshak` / `incident_current` / `pincell_*`（5） | 第6.4.3节（图5.53—5.54） | Marshak 真空/入射偏流（式 5.308）、镜面/白反射与自屏 | Marshak 误差 $\le 1.15\times10^{-4}$；扩散相对 $S_8$ 高估 $+1150.4\ \mathrm{pcm}$ |
| `modes_base` / `modes_perturbed`（2） | 第6.7.3节（图5.55） | 4 阶空间本征模、精确伴随动力学与一阶微扰（式 5.330） | 4 阶本征值误差 $\le 5.3\times10^{-15}$；微扰偏差 $0.062\%$ |
| `reed_s8_dsa` / `nodsa`（2） | 第6.8.1节（图5.56） | Reed 五区强吸收/严格真空/强散射 + DSA 加速 | 源迭代 $135\to73$（$1.85\times$ 加速），通量一致至 $9.20\times10^{-11}$ |
| `iaea2d_*`（3） | 第6.8.2节（图5.57—5.58） | IAEA 2D 四分之一堆芯、高阶模态、控制棒微扰与 6 组动力学 | Richardson 外推 $1.029499$（差 $-8.6\ \mathrm{pcm}$），$\mathrm{DR}=0.9731$ |
| `twigl_step` / `twigl_ramp`（2） | 第6.8.3节（图5.59） | TWIGL 两群阶跃/斜坡时空动力学与缓发先驱核精确消元 | $t=0.1\text{–}0.5\ \mathrm{s}$ 功率与文献基准偏差均 $\le 0.05\%$ |
| `dogleg_*`（4） | 第6.8.4节（图5.60—5.61） | Kobayashi 风格折线空腔通道屏蔽、射线效应与扩散失效 | 128 方向缓解射线效应；扩散出口高估近 $2\times$ |
| `lattice_s8`（1） | 第6.8.5节（图5.62） | $2\times2$ 棒分辨 $\mathrm{UO_2/MOX}$/毒物非均匀微组件 $S_8$ | $k_{\mathrm{eff}}=k^\dagger=0.697432$，清晰分辨热中子自屏凹陷 |

## 6.9 实施流程与常见错误

一个可复现的多群 FVM 求解流程可整理为：

```text
1. 读取几何、材料、群常数、缓发数据和边界说明
2. 检查长度/时间/能量单位、群索引、chi 归一化和散射矩阵方向
3. 构造单元—界面连接、体积、面积向量、材料界面和上游依赖图
4. 选择扩散或 SN 模型、角度求积、空间格式和时间格式
5. 空间离散：组装对流/扩散/移除系数（6.2）
6. 时间项：稳态跳过；瞬态加入 V/(v Δt) 并消元或迭代先驱核（6.3）
7. 边界：施加真空、反射、入流或 Robin 条件（6.4）
8. 源项与求解：固定源用扫描/源迭代/DSA；本征值用幂迭代（6.5）
9. 检查正性、时间步收敛和迭代收敛（6.6）
10. 重新计算反应率、泄漏和功率，做独立全局平衡；按目标功率归一化（6.7）
11. 分别完成线性、外迭代、空间、角度、时间和基准题验证（6.8）
```

常见实现错误包括：

- 把 $\phi=\int\psi\,\mathrm d\Omega$ 实现成不带 $w_m$ 的方向求和，或在 $S_N$ 裂变源中遗漏/重复 $4\pi$；
- 把 $\Sigma_{s,g'\to g}$ 的下标方向写反，使能量从高能群向低能群的转移错误；
- 用 $\Sigma_a$ 代替多群移除截面 $\Sigma_{r,g}$，从而漏掉群内外的散射平衡；
- 把瞬发产额、总产额和缓发份额重复计入裂变源；
- 在临界本征值迭代之外仍机械保留 $1/k$，导致瞬态物理被额外缩放；
- 用算术平均扩散系数处理强材料界面，或两侧界面没有使用同一个数值通量；
- 把真空边界理解为所有方向通量为零，或在真实表面上不加说明地令 $\phi_b=0$；
- 只按 $k$ 的尾数判断收敛，不检查裂变源、功率形状和真实本征残差；
- 在强散射粗网格上使用不一致 DSA，出现“越加速越发散”；
- 对负通量简单截零而不检查粒子数平衡，或把射线效应当成空间网格误差；
- 瞬态起点未做临界归一化或先驱核未取平衡值，无扰动时功率自行漂移；
- 用绝对通量计算功率前忘记本征向量归一化；
- 把不同版本基准题的几何、边界、群常数和参考值拼接比较。

**本项目实现要点**（`src/neutron/NeutronSolver.*`、`NeutronQuadrature.*`、`NeutronAdvanced.*`）：单元中心有限体积法；$S_N$ 提供一阶迎风与受限 MUSCL，按 Kahn 拓扑序直接扫描（有环方向改用 GMRES）；扩散模型支持轴向曲率泄漏 $D_gB_z^2$；DSA 仅用于一阶迎风 $S_N$；高阶本征模用分块子空间 Rayleigh–Ritz 迭代求解，并计算伴随通量与 $\beta_{\mathrm{eff}}$、$\Lambda$；时空动力学目前基于扩散模型，支持后向 Euler 与 Crank–Nicolson 先驱核消元；随流先驱核用于第9章的耦合计算。

## 本章小结

本章按一条固定的链路处理中子问题。**守恒方程**：一般输运方程在时间、空间、方向和能量上描述自由飞行、碰撞、散射、裂变和外源；多群 $S_N$ 保留方向变量，$P_1$ 近似把问题化为多群扩散。**空间离散**：有限体积积分把对流项和扩散项变成界面通量之和；迎风、菱形差分、指数和受限重构是界面值的不同封闭方式，扩散界面系数由通量连续导出。**时间积分**：$\theta$ 格式只改变对角元和右端项，停留在原位的先驱核可逐单元解析消元。**边界**：输运在入射方向给值，扩散用偏流关系消去边界通量。**源与求解**：散射源迭代处理角度和群间耦合，幂迭代给出 $k_{\mathrm{eff}}$ 与基波。**稳定性与收敛**：迎风与扩散离散是 M 矩阵格式；菱形差分要求 $\tau\le2$；源迭代谱半径为散射比 $c$，DSA 将其降到约 $0.22c$；幂迭代速度由优势比决定。

本征向量的绝对幅值需通过总功率归一化。可信结果不仅要给出通量和 $k_{\mathrm{eff}}$，还应给出反应率、泄漏、功率、反应性以及必要的伴随加权动力学参数，并通过独立粒子平衡、真实残差、空间—角度—时间收敛和经典基准验证。

## 习题

1. 从式（5.269）出发，说明每一项的物理意义，并检查角通量、散射源和裂变源的量纲。
2. 在单一缓发份额假设下，将式（5.269）的瞬发裂变源改写为 $(1-\beta)\nu\Sigma_f$ 形式，并说明何时这种改写不适用。
3. 推导无源、无缓发修正的稳态多群 $k$ 本征值方程，并解释为什么裂变项含有 $1/k_{\mathrm{eff}}$。
4. 从 $P_1$ 展开推导零阶和一阶角矩方程，说明忽略哪一项后才得到通常的 Fick 扩散律。
5. 证明式（5.277）的移除截面与多群散射平衡一致，并讨论 $(n,2n)$ 反应需要怎样额外处理。
6. 从一维控制体平衡推导迎风系数式（5.284），验证其对角占优和非负源下的非负性。
7. 推导菱形差分式（5.287）和指数格式式（5.288），讨论粗光学厚度网格上两者的差异。
8. 由界面通量连续推导式（5.294），证明等距离时得到调和平均扩散系数。
9. 推导 Marshak 条件 $J_n=\phi_b/2$ 和一般返照系数式（5.306），说明为什么物理表面上的 $\phi_b=0$ 不是一般真空条件。
10. 从 Marshak 入射偏流关系与两点扩散通量推导式（5.308），并给出矩阵对角项和右端项。
11. 证明幂迭代更新式（5.314），并说明通量归一化为什么不会改变本征值。
12. 对单群、单区模型解释为什么 $k$ 可能比空间裂变源分布更早表现收敛，并提出两个补充判据。
13. 推导后向 Euler 先驱核式（5.299）的消元形式，并给出无扰动稳态所需的初始先驱核浓度。
14. 从一阶广义本征方程微分推导式（5.330），讨论局部强扰动下一阶公式的误差来源。
15. 设计一套由纯吸收平板、IAEA 2D、Kobayashi 和 C5G7 组成的验证路线，分别为每一级列出输入、输出和失败判据。
16. 利用几何守恒式（5.280）证明迎风系数矩阵按行对角占优，说明非闭合单元面积矢量会破坏什么。
17. 对式（5.321）给出的源迭代，取 $c=0.99$，估计长波误差降低 $10^{-6}$ 所需迭代次数，并与 DSA 的上界比较。
18. 对 $\Lambda=5\times10^{-5}\ \mathrm s$、$\beta=0.0065$、$\rho=1.2\beta$ 的瞬发超临界情形，说明后向 Euler 的时间步应满足什么条件。

## 延伸阅读

1. Duderstadt, J. J., and Martin, W. R. *Transport Theory*. Wiley, 1979.
2. Lewis, E. E., and Miller, W. F. *Computational Methods of Neutron Transport*. Wiley, 1984；后由 American Nuclear Society 重印。
3. Bell, G. I., and Glasstone, S. *Nuclear Reactor Theory*. Van Nostrand Reinhold, 1970.
4. Stacey, W. M. *Nuclear Reactor Physics*. Wiley, 2007.
5. Adams, M. L., and Larsen, E. W. Fast iterative methods for discrete-ordinates particle transport calculations. *Progress in Nuclear Energy*, 2002, 40(1): 3–159. [DOI](https://doi.org/10.1016/S0149-1970(01)00023-3).
6. Alcouffe, R. E. Diffusion synthetic acceleration methods for the diamond-differenced discrete-ordinates equations. *Nuclear Science and Engineering*, 1977, 64: 344–355. [DOI](https://doi.org/10.13182/NSE77-1).
7. Reed, W. H. New difference schemes for the neutron transport equation. *Nuclear Science and Engineering*, 1971, 46: 309–314. [DOI](https://doi.org/10.13182/NSE46-309).
8. Noh, T. A study on diffusion approximations to neutron transport boundary conditions. *Journal of Nuclear Fuel Cycle and Waste Technology*, 2018, 16(2): 203–209. [DOI](https://doi.org/10.7733/jnfcwt.2018.16.2.203).
9. Argonne Code Center. *Benchmark Problem Book*, ANL-7416 及 Supplements 1–3. [RSICC 数据包说明](https://rsicc.ornl.gov/codes/mis/mis0/mis-004.html)。
10. Kobayashi, K., Sugimura, N., and Nagaya, Y. 3D radiation transport benchmark problems and results for simple geometries with void region. *Progress in Nuclear Energy*, 2001, 39(2): 119–144. [DOI](https://doi.org/10.1016/S0149-1970(01)00007-5)；[OECD/NEA 报告](https://www.oecd-nea.org/upload/docs/application/pdf/2020-01/nsc-doc2000-4.pdf)。
11. OECD/NEA. *Benchmark on Deterministic Transport Calculations Without Spatial Homogenisation: A 2-D/3-D MOX Fuel Assembly Benchmark*, NEA/NSC/DOC(2003)16. [报告全文](https://www.oecd-nea.org/upload/docs/application/pdf/2019-12/nsc-doc2003-16.pdf).
12. OECD/NEA. *Deterministic Time-Dependent Neutron Transport Benchmark without Spatial Homogenisation (C5G7-TD)*. [官方说明与数据入口](https://oecd-nea.org/jcms/pl_32145/deterministic-time-dependent-neutron-transport-benchmark-without-spatial-homogenisation-c5g7-td).
13. Wang, Y., Schunert, S., and Baker, B. A. *Rattlesnake: User Manual*, INL/EXT-15-37337, 2015/2016. [INL 报告](https://inldigitallibrary.inl.gov/sites/sti/sti/Sort_8838.pdf)。包含 $S_N$、$P_N$、扩散、边界、瞬态和多个经典算例的实现说明。
14. OpenMC. [Eigenvalue Methods](https://docs.openmc.org/en/stable/methods/eigenvalue.html)、[Tallies](https://docs.openmc.org/en/stable/methods/tallies.html) 和 [Kinetics Parameters](https://docs.openmc.org/en/stable/usersguide/kinetics.html)。用于理解参考解、反应率统计、源收敛和伴随加权量。
15. 李卫、刘晓晶、柴翔、赵鹏程. 基于有限体积法的中子扩散和输运算法开发. *核技术*, 2025, 48(1): 010603. [DOI](https://doi.org/10.11889/j.0253-3219.2025.hjs.48.240037).
16. Takeda, T., et al. *3-D Neutron Transport Benchmarks*, NEACRP-L-330, OECD/NEA, 1991；相关[三维输运程序结果汇总](https://inis.iaea.org/records/32nwz-06137/files/22085401.pdf?download=1).
