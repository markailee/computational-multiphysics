---
marp: true
theme: default
size: 16:9
paginate: true
footer: 计算多物理场 · 中子输运与核热流耦合：直观解释、完整推导及40组计算
---
<style>
section{font-family:"Noto Sans CJK SC","Microsoft YaHei",Arial,sans-serif;background:#f7fafc;color:#183247;font-size:23px;line-height:1.38;padding:34px 48px 38px}
h1{color:#0d3f60;font-size:39px;border-bottom:3px solid #168096;padding-bottom:9px;margin:0 0 17px}
h2{color:#0d3f60;font-size:28px;border-bottom:2px solid #c9dfe5;padding-bottom:5px;margin:0 0 12px}
h3{color:#137c8b;font-size:22px;margin:4px 0 7px}
strong{color:#0d6370} em{color:#d66b38;font-style:normal;font-weight:600}
ul,ol{margin:4px 0;padding-left:1.25em} li{margin:5px 0} p{margin:5px 0}
table{font-size:16.5px;width:100%;border-collapse:collapse;margin:6px 0} th{background:#e2eff2;color:#0d3f60} th,td{padding:4.5px 7px;border-bottom:1px solid #bdccd6}
.tiny table{font-size:14px}.small table{font-size:15.5px}
code{background:#eaf0f4;color:#103e58;font-size:.88em;padding:1px 5px;border-radius:4px} pre{font-size:16px;line-height:1.3;padding:10px 13px;background:#edf3f7;border-radius:8px}
.columns{display:grid;grid-template-columns:1fr 1fr;gap:20px;align-items:start}.cols3{display:grid;grid-template-columns:1fr 1fr 1fr;gap:15px;align-items:start}.c55{display:grid;grid-template-columns:56% 44%;gap:18px;align-items:start}.c45{display:grid;grid-template-columns:44% 56%;gap:18px;align-items:start}.c40{display:grid;grid-template-columns:38% 62%;gap:18px;align-items:start}
.small{font-size:19px}.tiny{font-size:16px}.box,.warm,.card{border-radius:7px;padding:9px 13px;margin-top:7px}.box{background:#e7f1f5;border-left:5px solid #137c8b}.warm{background:#fff1e8;border-left:5px solid #ef8354}.card{background:#fff;border:1.5px solid #c9dfe5}.center{text-align:center}.foot{font-size:17px;color:#536c7c;margin-top:12px}
img{display:block;margin:5px auto;max-width:100%;max-height:420px;object-fit:contain}
section.lead{background:linear-gradient(135deg,#eaf3f6,#f7fafc 60%,#e4f1f5);display:flex;flex-direction:column;justify-content:center}section.lead h1{font-size:44px;border:0}section.lead h2{font-size:26px;border:0;color:#137c8b}
section.divider{background:linear-gradient(135deg,#0d3f60,#137c8b);color:#fff;display:flex;flex-direction:column;justify-content:center}section.divider h1{color:#fff;border-color:#ef8354}section.divider h2{color:#cceef5;border:0;font-weight:400}
section::after{color:#6c8391;font-size:15px}
</style>

<!-- _class: lead -->
<!-- _paginate: false -->

# 中子输运与核—热—流耦合

## 直观解释 + 逐步推导 + 28组中子学及12组N–TH计算

先用“**产生、消失、泄漏**”理解输运，再按教材顺序推出**方程、有限体积离散、时间积分、边界、源项与迭代、稳定性**，然后闭合**中子—热—流耦合**，最后逐组读懂算例。

<div class="foot">对应教材：第6章（中子输运与扩散）、第9章（中子—热—流耦合）；结果取自当前 validation CSV 指标表</div>

---

## 1. 中子计算其实在记一本账

对一个位置、一个能量群、一个飞行方向，中子数量只有四类变化：

<div class="cols3">
<div class="card">

### 产生
裂变产生新中子；其他方向/能群散射进来；外源和缓发先驱核衰变提供中子。

</div>
<div class="card">

### 消失
被吸收；散射到其他方向或能群；先驱核随时间衰变。

</div>
<div class="card">

### 迁移与泄漏
中子沿方向 $\boldsymbol\Omega$ 自由飞行，穿过控制体面；穿出外边界即泄漏。

</div>
</div>

<div class="box">

**所有模型都在做同一件事：让“积累 = 产生 − 消失 − 净流出”成立。** $S_N$ 保留方向，扩散模型把方向信息简化成净流 $\mathbf J=-D\nabla\phi$。

</div>

| 符号 | 含义 | 直观理解 |
|---|---|---|
| $\psi_g(\mathbf r,\boldsymbol\Omega,t)$ | 第 $g$ 群角通量 | 某处、某能群、朝某方向飞行的中子 |
| $\phi_g=\int_{4\pi}\psi_g\,\mathrm d\Omega$ | 标量通量 | 所有方向合在一起的中子轨迹密度 |
| $\Sigma_t,\Sigma_a,\Sigma_f$ | 总、吸收、裂变宏观截面 | 单位路程发生相应反应的概率 |
| $k_{\mathrm{eff}}$ | 有效增殖因子 | 一代中子与上一代中子数量之比 |

---

## 2. 从 Boltzmann 方程到可计算模型

时间相关输运方程可概括为

$$
\boxed{
\frac1{v_g}\frac{\partial\psi_g}{\partial t}
+\boldsymbol\Omega\cdot\nabla\psi_g
+\Sigma_{t,g}\psi_g
=S_{s,g}+S_{f,g}+S_{d,g}+Q_g
}.
$$

- $\partial_t\psi_g/v_g$：中子数随时间的积累；
- $\boldsymbol\Omega\cdot\nabla\psi_g$：定向飞行造成的净流出；
- $\Sigma_t\psi_g$：碰撞移除；
- 右端：散射、裂变、缓发和外源输入。

<div class="columns small">
<div class="card">

### $S_N$：保留方向
选 $M$ 个方向 $(\boldsymbol\Omega_m,w_m)$，每个方向解一个输运方程，再加权求和：

$$
\phi_g\approx\sum_{m=1}^{M}w_m\psi_{g,m},\qquad \sum_mw_m=4\pi.
$$

适合真空通道、强吸收体、强非均匀栅元。

</div>
<div class="card">

### 扩散：只保留净流
当介质散射充分、通量方向分布接近各向同性时：

$$
\mathbf J_g=-D_g\nabla\phi_g,
\qquad D_g=\frac{1}{3\Sigma_{\mathrm{tr},g}}.
$$

适合大型堆芯扩散计算，成本更低，但适用条件必须检查。

</div>
</div>

---

## 3. 模型选择：先看物理，再选数值方法


![h:350 中子模型简化层次](assets/neutron-hierarchy-simplification.svg)


<div class="tiny box">

**FVM、FDM、FEM 是空间离散方法，$S_N$、$P_1$、扩散是物理近似层次。** 两套选择可以组合。本项目以控制体 FVM 为主：内部面只存一个通量，两侧反号，因此局部和全局粒子收支可检查。

</div>

---

## 4. 三种问题类型：本征、固定源、瞬态

| 类型 | 计算什么 | 最关键的公式或检查 |
|---|---|---|
| $k_{\mathrm{eff}}$ 本征问题 | 链式反应能否自持、基本功率形状 | $\mathsf A\boldsymbol\Phi=k_{\mathrm{eff}}^{-1}\mathsf F\boldsymbol\Phi$；$k=1$ 临界 |
| 固定源问题 | 外源给定时的通量、吸收和泄漏 | $\mathsf A\boldsymbol\Phi=\mathbf q$；总产生与总损失平衡 |
| 瞬态动力学 | 功率如何随时间变化 | 去掉稳态 $1/k_{\mathrm{eff}}$，同时推进通量和先驱核 |

缓发先驱核满足

$$
\frac{\partial C_i}{\partial t}=\beta_i\sum_g\nu\Sigma_{f,g}\phi_g-\lambda_iC_i
\quad\text{（固态燃料、无流动）}.
$$

后向 Euler 或 Crank–Nicolson 可先解出 $C_i^{n+1}$ 并代回中子方程，形成无分裂隐式系统。

<div class="warm">

**初始临界态不等于真实瞬态仍可除以 $k_{\mathrm{eff}}$。** 稳态 $k$ 是归一化参数；真实瞬态必须保留实际的瞬发与缓发源时间关系。

</div>

---

## 5. 讲义路线：与教材章节一一对应

| 部分 | 回答的问题 | 教材 | 幻灯片 |
|---|---|---|---|
| 控制方程与近似 | 解什么方程、舍掉了什么 | 6.1 | A1—A9 |
| 有限体积空间离散 | 控制体上的系数怎么来 | 6.2 | A10—A17 |
| 时间积分与先驱核 | 怎样推进一个时间步 | 6.3 | A18—A19 |
| 边界条件 | 外边界进入哪个系数 | 6.4 | A20—A23 |
| 源项与迭代 | 线性系统怎样求解 | 6.5 | A24—A27 |
| 稳定性与收敛 | 何时出负值、发散、变慢 | 6.6 | A28—A30 |
| 物理量与基准 | 输出什么、和谁比较 | 6.7—6.9 | A31—A34 |
| 中子—热—流耦合 | 交换什么、按什么顺序迭代 | 第9章 | B1—B14 |
| 40组计算 | 结果能说明什么 | 6.8.7、9.5 | C1—C20 |

<div class="box small">

**读法建议：** 每一步离散都问三件事——未知量放在哪里、面上的值怎么取、收支是否守恒。

</div>

---

<!-- _class: divider -->
<!-- _paginate: false -->

# Track A · 中子输运与有限体积推导

## 教材第6章：控制方程 → 空间离散 → 时间积分 → 边界 → 源项与迭代 → 稳定性 → 物理量与算例

---

## A1. Boltzmann 方程：从相空间小体积的收支写出（教材6.1.2）

定义角数密度 $n_\psi(\mathbf r,E,\boldsymbol\Omega,t)$、速率 $v(E)$ 与角通量 $\psi=vn_\psi$：
$$
\phi=\int_{4\pi}\psi\,d\Omega,\qquad \mathbf J=\int_{4\pi}\boldsymbol\Omega\psi\,d\Omega.
$$

在 $dV\,dE\,d\Omega$ 内，**积累 = 散射进入 + 裂变/缓发/外源产生 − 碰撞移除 − 自由飞行净流出**：
$$
\boxed{\frac1{v(E)}\partial_t\psi+\boldsymbol\Omega\cdot\nabla\psi+\Sigma_t\psi
=S_s+S_p+S_d+Q}.
$$

<div class="columns tiny">
<div>

**三个源项的完整形式**
$$
S_s=\int_0^\infty\!\!\int_{4\pi}\Sigma_s(E'\!\to E,\boldsymbol\Omega'\!\to\boldsymbol\Omega)\psi'\,d\Omega'dE',
$$
$$
S_p=\frac{\chi_p(E)}{4\pi}\int_0^\infty\nu_p\Sigma_f\phi'\,dE',
\qquad S_d=\frac1{4\pi}\sum_i\chi_{d,i}(E)\lambda_iC_i.
$$

</div>
<div>

**先驱核给出历史记忆**
$$
\boxed{\partial_tC_i=\int_0^\infty\beta_i\nu\Sigma_f\phi'\,dE'-\lambda_iC_i}.
$$

单一缓发份额模型常取 $\nu_p=(1-\beta)\nu$，避免瞬发与缓发重复计数。自由飞行项是沿 $\boldsymbol\Omega$ 的定向迁移，不是流体携带中子的 $\mathbf u\cdot\nabla\psi$。

</div>
</div>

---

## A2. Monte Carlo 与 Boltzmann 方程的关系（教材6.1.2）

令 $x=(\mathbf r,E,\boldsymbol\Omega)$，$\varrho(x)$ 为碰撞密度，$K(x'\to x)$ 包含自由飞行衰减和碰撞转移。固定源问题可写成
$$
\varrho=S_c+\mathcal K\varrho
\quad\Longrightarrow\quad
\varrho=(I-\mathcal K)^{-1}S_c=\sum_{j=0}^{\infty}\mathcal K^jS_c.
$$

**Neumann 级数第 $j$ 项就是第 $j$ 代碰撞贡献。** Monte Carlo 用随机历史抽样这个级数，而不是在空间、能量、方向上逐格离散。

<div class="columns small">
<div class="card">

**一条历史怎样抽样**
1. 从外源分布抽 $(\mathbf r_0,E_0,\boldsymbol\Omega_0)$；
2. 均匀介质自由程 $s=-\ln\xi/\Sigma_t$；
3. 以 $p_x=\Sigma_x/\Sigma_t$ 抽碰撞类型；
4. 按散射核抽出射能量和方向；
5. 裂变产额入银行或继续跟踪；泄漏/吸收/轮盘赌终止。

</div>
<div class="card">

**各向同性方向不能错误抽样**
$$
\mu=2\xi_1-1,\quad \varphi=2\pi\xi_2,
$$
$$
\boldsymbol\Omega=(\sqrt{1-\mu^2}\cos\varphi,\sqrt{1-\mu^2}\sin\varphi,\mu).
$$

三个方向余弦不能分别独立均匀抽取。权重窗、分裂和轮盘赌只改变抽样概率与权重，正确实现时期望不变。

</div>
</div>

---

## A3. Monte Carlo 估计量、统计误差与本征代（教材6.1.2）

径迹长度估计器利用粒子在区域内的全部轨迹：
$$
\boxed{\widehat\phi_{V,g}=\frac1{NV}\sum_jW_j\ell_j,\qquad
\widehat R_{x,V,g}=\Sigma_{x,g}\widehat\phi_{V,g}}.
$$

独立历史记分 $X_j$ 的样本均值与标准误：
$$
\overline X=\frac1N\sum_jX_j,\qquad
s_X^2=\frac1{N-1}\sum_j(X_j-\overline X)^2,\qquad
\boxed{\operatorname{SE}(\overline X)=s_X/\sqrt N}.
$$

标准误减半约需4倍历史数，即 $N^{-1/2}$ 收敛；深穿透问题还需方差缩减。

<div class="box small">

**$k$ 本征值模拟**：跟踪一代裂变中子，收集下一代裂变源银行，以相邻代中子数比更新 $k$。先用非活跃代使源分布趋近基波，再在活跃代统计。相邻代存在相关性，必须同时检查 $k$ 与源分布收敛；统计涨落变小不代表核数据、几何或源收敛偏差消失。

</div>

---

## A4. 多群凝聚与 $S_N$ 方向离散（教材6.1.3）

能量区间积分定义 $\psi_g=\int_{E_g}^{E_{g-1}}\psi\,dE$。群常数由群内谱加权，而非任取一点：
$$
\Sigma_{x,g}=\frac{\int_g\Sigma_x(E)\psi(E)\,dE}{\int_g\psi(E)\,dE},
\qquad \chi_g=\int_g\chi(E)\,dE,
\qquad \frac1{v_g}=\frac{\int_gv(E)^{-1}\psi(E)\,dE}{\int_g\psi(E)\,dE}.
$$

方向积分用求积 $(\boldsymbol\Omega_m,w_m)$ 替代：
$$
\int_{4\pi}f(\boldsymbol\Omega)\,d\Omega\approx\sum_{m=1}^Mw_mf(\boldsymbol\Omega_m),
\qquad \sum_mw_m=4\pi,\qquad \phi_g=\sum_mw_m\psi_{g,m}.
$$

稳态多群 $S_N$：
$$
\boxed{\boldsymbol\Omega_m\cdot\nabla\psi_{g,m}+\Sigma_{t,g}\psi_{g,m}
=S_{g,m}^{\mathrm{scat}}+\frac{\chi_g}{4\pi k_{\mathrm{eff}}}\sum_{g'}\nu\Sigma_{f,g'}\phi_{g'}+Q_{g,m}}.
$$

保留 $P_1$ 散射时：
$$
S_{g,m}^{\mathrm{scat}}=\frac1{4\pi}\sum_{g'}
[\Sigma_{s,0,g'\to g}\phi_{g'}+3\Sigma_{s,1,g'\to g}\boldsymbol\Omega_m\cdot\mathbf J_{g'}].
$$

<div class="tiny warm">

散射矩阵按“源群 $g'$ → 目标群 $g$”读取。微分散射截面含 $\mathrm{sr}^{-1}$，角矩系数不含；$P_0$ 各向同性核为 $\Sigma_{s,0}/(4\pi)$，漏写或重复 $4\pi$ 都会破坏粒子平衡。

</div>

---

## A5. 离散方向、入流边界与特征线有界性（教材6.1.3）

$\boldsymbol\Omega_m$ 是预定单位方向，不是通量梯度算出的速度。二维 $x,y$ 对流只用 $\Omega_{mx},\Omega_{my}$，但 $\Omega_{mz}$ 仍参与三维方向归一化、散射角和求积权重。

控制体积分给出
$$
\int_{V_P}\boldsymbol\Omega_m\cdot\nabla\psi_{g,m}\,dV
=\sum_fA_f\mu_{m,f}\psi_{g,m,f},\qquad \mu_{m,f}=\boldsymbol\Omega_m\cdot\mathbf n_f.
$$

- $\mu_{m,f}>0$：流出；$\mu_{m,f}<0$：流入；$\mu=0$：与面相切。
- 一阶双曲方程只在**入射方向**给定 $\psi^{in}$；真空入射为零，出射由域内计算，不能全部方向同时强加边界值。

沿特征线 $s$，令右端源为 $q$：
$$
\frac{d\psi}{ds}+\Sigma_t\psi=q
\Longrightarrow
\psi(s)=\psi(0)e^{-\int_0^s\Sigma_tds'}
+\int_0^sq(s')e^{-\int_{s'}^s\Sigma_tds''}ds'.
$$

非负入流、初值和源因此给出非负连续解；常系数时 $0\le\psi\le\max\{\psi(0),q/\Sigma_t\}$。三维显式迎风的一个常见限制为
$$
v_g\Delta t\left(\frac{|\Omega_{mx}|}{\Delta x}+\frac{|\Omega_{my}|}{\Delta y}+\frac{|\Omega_{mz}|}{\Delta z}\right)\le1.
$$

---

## A6. $k_{\mathrm{eff}}$ 本征值为什么会出现（教材6.1.3）

把泄漏、吸收、净散射迁移记为 $\mathsf A$，裂变产生记为 $\mathsf F$。无独立外源稳态齐次方程为
$$
\mathsf A\boldsymbol\Psi=\mathsf F\boldsymbol\Psi.
$$

一般材料下它不存在非零正解：产生大于损失会增长，小于损失会衰减。为寻找临界基波形状，设想把裂变产额缩放为 $\nu/k_{\mathrm{eff}}$：
$$
\boxed{\mathsf A\boldsymbol\Psi=\frac1{k_{\mathrm{eff}}}\mathsf F\boldsymbol\Psi
\quad\Longleftrightarrow\quad
\mathsf A^{-1}\mathsf F\boldsymbol\Psi=k_{\mathrm{eff}}\boldsymbol\Psi}.
$$

全空间、方向、能量积分给出
$$
\boxed{k_{\mathrm{eff}}=\frac{\mathcal P_f}{\mathcal L+\mathcal A}}.
$$

- $k>1$：未缩放系统趋向增长；$k<1$：衰减；$k=1$：临界。
- 本征向量只决定通量形状，绝对幅值还要按功率归一化。
- $1/k$ 是构造稳态本征问题的数学缩放，真实瞬态不能机械保留。
- $\alpha$ 时间本征值描述 $e^{\alpha t}$ 的自然增长率，和 $k$ 临界判据一致但数值一般不同。

---

## A7. $P_1$ 角矩：两个球面积分导出矩方程（教材6.1.4，式5.273—5.274）

保留零阶和一阶角矩：
$$
\boxed{\psi\approx\frac1{4\pi}(\phi+3\boldsymbol\Omega\cdot\mathbf J)}.
$$

所需积分恒等式：
$$
\int_{4\pi}d\Omega=4\pi,\qquad
\int_{4\pi}\boldsymbol\Omega\,d\Omega=0,\qquad
\int_{4\pi}\boldsymbol\Omega\otimes\boldsymbol\Omega\,d\Omega=\frac{4\pi}{3}\mathsf I.
$$

<div class="columns small">
<div class="card">

**零阶矩：直接积分**
定向迁移项变为 $\nabla\cdot\mathbf J$：
$$
\boxed{\frac1v\partial_t\phi+\nabla\cdot\mathbf J+\Sigma_t\phi=S_0}.
$$

</div>
<div class="card">

**一阶矩：乘 $\boldsymbol\Omega$ 再积分**
迁移项用二阶张量积分：
$$
\int\boldsymbol\Omega(\boldsymbol\Omega\cdot\nabla)\psi\,d\Omega
=\frac13\nabla\phi.
$$

本群 $P_1$ 散射并入 $\Sigma_{\mathrm{tr}}=\Sigma_t-\Sigma_{s,1}$：
$$
\boxed{\frac1v\partial_t\mathbf J+\frac13\nabla\phi+\Sigma_{\mathrm{tr}}\mathbf J=\mathbf Q_1}.
$$

</div>
</div>

---

<style scoped>section{font-size:21.5px}</style>

## A8. 从矩方程到 Fick 定律和多群扩散（教材6.1.4，式5.275—5.277）

在一阶矩方程中引入三个近似：
1. 中子流准稳态：$v^{-1}\partial_t\mathbf J\approx0$；
2. 外源一阶矩可忽略：$\mathbf Q_1\approx0$；
3. 线性各向异性散射：$\Sigma_{s,1}=\bar\mu_0\Sigma_s$。

直接反解得
$$
\boxed{\mathbf J=-D\nabla\phi,\qquad D=\frac1{3\Sigma_{\mathrm{tr}}}
=\frac1{3(\Sigma_t-\Sigma_{s,1})}}.
$$

代回零阶方程，并把本群散射从右端移到左端：
$$
\boxed{-\nabla\cdot(D_g\nabla\phi_g)+\Sigma_{r,g}\phi_g
=\sum_{g'\ne g}\Sigma_{s,g'\to g}\phi_{g'}
+\frac{\chi_g}{k_{\mathrm{eff}}}\sum_{g'}\nu\Sigma_{f,g'}\phi_{g'}+Q_g},
$$
$$
\boxed{\Sigma_{r,g}=\Sigma_{t,g}-\Sigma_{s,g\to g}
=\Sigma_{a,g}+\sum_{g'\ne g}\Sigma_{s,g\to g'}}.
$$

**移除 = 吸收 + 散射离开本群。** $(n,2n)$ 等多中子反应需另加实际产生项。扩散不是新增的物理机制，而是对定向输运的闭合近似；真空通道、强吸收体、点源附近和几个平均自由程区域内应回到输运模型，不能只靠加密网格弥补模型误差。

---

## A9. FVM、FDM、FEM：物理近似与空间离散分开（教材6.1.5）

三种空间离散最终都可写为
$$
\boxed{\mathsf A\mathbf x=\frac1{k_{\mathrm{eff}}}\mathsf F\mathbf x+\mathbf q}.
$$

| 方法 | 从哪一步出发 | 守恒/实现要点 |
|---|---|---|
| FVM | 控制体积分守恒方程 | 共享面通量大小相等、符号相反；适合非结构和材料跃变 |
| FDM | 直接近似网格点导数 | 规则网格常与 FVM 同模板；材料界面和边界仍需守恒 |
| FEM | 弱形式与形函数 | 扩散常用连续 Galerkin；一阶 $S_N$ 常用 DG 或迎风稳定化 |

<div class="box small">

$S_N$、$P_1$、扩散决定**保留多少方向和物理近似**；FVM、FDM、FEM决定**怎样离散空间**。本征问题时 $\mathbf q=0$；固定源问题保留真实外源，不能无说明地再次引入本征缩放。

</div>

---

## A10. 控制体、界面与离散守恒（教材6.2.1，式5.279—5.280）

单元中心 FVM：网格单元就是控制体 $V_P$，未知量是单元平均值。

![h:300 单元中心控制体、外法向与入射出射面](../figures/chap6/nfvm-01-control-volume.svg)

<div class="columns small">
<div class="box">

**散度定理把体积分变成面通量**
$$
\int_{V_P}\boldsymbol\Omega_m\cdot\nabla\psi_{g,m}\,dV=\sum_{f}A_f\,\mu_{m,f}\,\psi_{g,m,f},
\quad\mu_{m,f}=\boldsymbol\Omega_m\cdot\mathbf n_f
$$

</div>
<div class="warm">

**两条守恒要求**
闭合单元 $\sum_fA_f\mathbf n_f=\mathbf 0$，即出射与入射投影面积相等；内部面只算**一个**通量，两侧符号相反。

</div>
</div>

---

## A11. $S_N$ 控制体平衡与迎风系数（教材6.2.2—6.2.3，式5.281—5.284）

后向 Euler 控制体平衡：
$$
\boxed{\frac{V_P}{v_g\Delta t}(\psi_{g,m,P}^{n+1}-\psi_{g,m,P}^n)
+\sum_fA_f\mu_{m,f}\psi_{g,m,f}^{n+1}
+V_P\Sigma_{t,g,P}\psi_{g,m,P}^{n+1}=V_Pq_{g,m,P}}.
$$

迎风面值：流出取本单元，流入取上游邻居：
$$
\psi_{g,m,f}=\begin{cases}\psi_{g,m,P},&\mu_{m,f}\ge0,\\
\psi_{g,m,N},&\mu_{m,f}<0.\end{cases}
$$

把出流留主对角线、入流放邻点：
$$
\boxed{a_{P,g,m}\psi_{g,m,P}=\sum_Na_{N,g,m}\psi_{g,m,N}+b_{g,m,P}},
$$
$$
a_N=A_f\max(-\mu_{m,f},0),\qquad
a_P=\frac{V_P}{v_g\Delta t}+V_P\Sigma_{t,g,P}
+\sum_fA_f\max(\mu_{m,f},0),
$$
$$
b_{g,m,P}=\frac{V_P}{v_g\Delta t}\psi_{g,m,P}^n+V_Pq_{g,m,P}+b^{in}_{g,m,P}.
$$

稳态时令时间系数为零；入流边界贡献 $b^{in}=\sum_bA_b\max(-\mu_{m,b},0)\psi^{in}_{g,m,b}$。

---

## A12. 输运扫描：按上游顺序逐单元求解（教材6.2.3）

![h:290 结构网格上两个方向象限的扫描层级](../figures/chap6/nfvm-02-sweep-order.svg)

<div class="columns small">
<div class="card">

**为什么不用解大矩阵**
迎风下单元只依赖上游邻居，按依赖顺序每个单元做一次除法
$$
\psi_P=\Big(\sum_Na_N\psi_N+b_P\Big)\big/a_P .
$$
同一层级互不依赖，可并行。

</div>
<div class="card">

**非结构网格**
每个方向建上游依赖图，拓扑排序（Kahn 算法）得到顺序。图中有环时无法单次扫完：本项目对该方向改为组装稀疏矩阵用 GMRES。反射边界和散射耦合仍需外层迭代。

</div>
</div>

---

## A13. 菱形差分与指数格式（教材6.2.4，式5.285—5.288）

单元平衡 $|\mu|(\psi_{out}-\psi_{in})+\Sigma_th\bar\psi=hq$ 是精确的，但有两个未知量，要补一个**封闭关系**。

![h:255 三种封闭关系在两种光学厚度下的比较](../figures/chap6/nfvm-03-cell-schemes.svg)

<div class="columns small">
<div class="card">

**菱形差分** $\bar\psi=(\psi_{in}+\psi_{out})/2$，无源时
$$
\psi_{out}=\frac{1-\tau/2}{1+\tau/2}\,\psi_{in},\qquad\tau=\frac{\Sigma_th}{|\mu|}
$$
二阶精度；$\tau>2$ 时为负。

</div>
<div class="card">

**指数格式**（常系数特征线精确积分）
$$
\psi_{out}=\psi_{in}e^{-\tau}+\frac{q}{\Sigma_t}\left(1-e^{-\tau}\right)
$$
保正；$\Sigma_t\to0$ 时用极限形式。

</div>
</div>

---

## A14. 受限二阶重构与延迟修正（教材6.2.5，式5.289—5.290）

在上游单元 $U$ 内线性重构，限制器 $0\le\alpha_U\le1$ 抑制新极值：
$$
\psi_f^{HO}=\psi_U+\alpha_U\,\nabla\psi_U\cdot(\mathbf x_f-\mathbf x_U).
$$

矩阵仍用迎风系数，高阶差值 $\delta_f=\psi_f^{HO}-\psi_U$ 用上一次迭代值放到右端：
$$
\boxed{b_U\leftarrow b_U-A_f|\mu_{m,f}|\,\delta_f,\qquad b_D\leftarrow b_D+A_f|\mu_{m,f}|\,\delta_f}
$$

<div class="columns small">
<div class="box">

**守恒：** 上、下游单元修正量等值反号；出射边界面也用重构值计算泄漏。
**代价：** 保留扫描结构，但要多次迭代（纯吸收算例 9 次 → 40 次）。

</div>
<div class="warm">

**注意：** 重构面值将为负时，实现中把 $\delta_f$ 截到 $-\psi_U$。限制器使格式依赖解本身，实测收敛阶约 **1.4**，低于名义二阶。

</div>
</div>

---

## A15. 扩散有限体积：界面扩散系数（教材6.2.6，式5.291—5.294）

![h:250 材料界面两侧的通量剖面与连续扩散流](../figures/chap6/nfvm-04-interface-diffusion.svg)

两侧扩散流相等，消去界面值 $\phi_f$：
$$
J_{n,f}=D_P\frac{\phi_P-\phi_f}{d_{Pf}}=D_N\frac{\phi_f-\phi_N}{d_{Nf}}
\;\Rightarrow\;
\boxed{J_{n,f}=\frac{D_{\mathrm{eff}}}{d_{PN}}(\phi_P-\phi_N),\quad D_{\mathrm{eff}}=\frac{d_{PN}}{d_{Pf}/D_P+d_{Nf}/D_N}}
$$

<div class="box small">

两半单元的**扩散阻力串联**；等距时为调和平均 $2D_PD_N/(D_P+D_N)$，偏向扩散系数小的一侧。算术平均在材料跃变处会给出错误的界面流。

</div>

---

## A16. 扩散有限体积：主对角线、右端与群源（教材6.2.6，式5.295）

令 $G_{g,f}=A_fD_{\mathrm{eff}}/d_{PN}$，单元方程为
$$
\boxed{a_{P,g}\phi_{g,P}=\sum_NG_{g,f}\phi_{g,N}+b_{g,P}},
$$
$$
\boxed{a_{P,g}=\frac{V_P}{v_g\Delta t}+V_P\Sigma_{r,g,P}
+\sum_fG_{g,f}+G^{ext}_{g,P}},
$$
$$
b_{g,P}=\frac{V_P}{v_g\Delta t}\phi_{g,P}^n+V_PS_{g,P}+b^{ext}_{g,P}.
$$

群源包含群间散射、裂变和独立外源：
$$
\boxed{S_{g,P}=\sum_{g'\ne g}\Sigma_{s,g'\to g,P}\phi_{g',P}
+\frac{\chi_{g,P}}{k_{\mathrm{eff}}}\sum_{g'}\nu\Sigma_{f,g',P}\phi_{g',P}+Q_{g,P}}.
$$

<div class="box small">

全部群联立时，群间散射和裂变形成非对角块；按群 Gauss–Seidel 时，这些项暂时放入 $b_{g,P}$。只有向下散射可按能量单向扫描；热群向上散射必须迭代或联立求解。

</div>

---

## A17. 扩散 FEM 弱形式与 FDM 对应（教材6.2.7，式5.296）

扩散方程乘试探函数 $w_g$ 并分部积分，Robin 边界 $J_n=\gamma\phi$ 自然进入面积分：
$$
\boxed{
\begin{aligned}
&\int_VD_g\nabla w_g\cdot\nabla\phi_g\,dV
+\int_V\Sigma_{r,g}w_g\phi_g\,dV
+\int_{\partial V}\gamma w_g\phi_g\,dA\\
&\quad-\sum_{g'\ne g}\int_V\Sigma_{s,g'\to g}w_g\phi_{g'}\,dV\\
&\qquad=\frac1k\sum_{g'}\int_V\chi_g\nu\Sigma_{f,g'}w_g\phi_{g'}\,dV
+\int_Vw_gQ_g\,dV.
\end{aligned}}
$$

代入 $\phi_g=\sum_aN_a\phi_{g,a}$ 就得到扩散、移除、散射和裂变矩阵；反射 $\gamma=0$ 时边界积分消失。

<div class="box small">

规则长方体上，单元中心 FVM 与 FDM 常得到相同五点/七点模板，但自由度位置不同不能仅凭矩阵外观判断等价。对一阶 $S_N$，间断 FEM 在单元界面使用与迎风 FVM 相同的数值通量，因此可看作分片多项式有限体积思想的推广。

</div>

---

## A18. 时间积分与先驱核消元：BE 与 CN（教材6.3.1—6.3.3，式5.297—5.301）

瞬态系统去掉稳态 $1/k$，写为
$$
\mathsf M_v\frac{d\boldsymbol\Phi}{dt}+\mathsf A\boldsymbol\Phi
=\mathsf F_p\boldsymbol\Phi+\sum_i\mathsf D_i\mathbf C_i+\mathbf Q,
\qquad
\frac{d\mathbf C_i}{dt}+\lambda_i\mathbf C_i=\mathsf P_{d,i}\boldsymbol\Phi.
$$

<div class="columns tiny">
<div class="card">

**后向 Euler**
$$
\mathbf C_i^{n+1}=\frac{\mathbf C_i^n+\Delta t\mathsf P_{d,i}\boldsymbol\Phi^{n+1}}{1+\lambda_i\Delta t}.
$$

代回通量：
$$
\left(\frac{\mathsf M_v}{\Delta t}+\mathsf A-\mathsf F_p
-\sum_i\frac{\Delta t\mathsf D_i\mathsf P_{d,i}}{1+\lambda_i\Delta t}\right)\boldsymbol\Phi^{n+1}
=\frac{\mathsf M_v}{\Delta t}\boldsymbol\Phi^n
+\sum_i\frac{\mathsf D_i\mathbf C_i^n}{1+\lambda_i\Delta t}+\mathbf Q^{n+1}.
$$

</div>
<div class="card">

**Crank–Nicolson**
$$
\mathbf C_i^{n+1}
=\frac{1-\lambda_i\Delta t/2}{1+\lambda_i\Delta t/2}\mathbf C_i^n
+\frac{\Delta t/2}{1+\lambda_i\Delta t/2}
\mathsf P_{d,i}(\boldsymbol\Phi^n+\boldsymbol\Phi^{n+1}).
$$

同样精确代回，二阶精度、A 稳定，但大步长下可能振荡（A29）。二维有限高度模型还可在 $\mathsf A$ 中加入轴向泄漏 $D_gB_z^2$。

</div>
</div>


---

## A19. 初始临界与随流先驱核（教材6.3.4—6.3.5）

<div class="columns small">
<div class="card">

### 瞬态从临界稳态出发
1. 解稳态本征问题得 $k_0,\boldsymbol\Phi_0$，按目标功率归一化；
2. 整个瞬态把 $\nu\Sigma_f$ 除以 $k_0$（只除一次）；
3. 取 $\mathbf C_i(0)=\mathsf P_{d,i}\boldsymbol\Phi_0/\lambda_i$；
4. 先验证无扰动时功率不变，再加扰动。

</div>
<div class="card">

### 先驱核随流体迁移时
$$
\partial_tC_i+\nabla\cdot(\mathbf UC_i)-\nabla\cdot(D\nabla C_i)+\lambda_iC_i=S_i
$$
各单元不再独立，**逐单元消元失效**。每个时间步内交替求解先驱核输运方程和通量方程直到收敛（见 B6—B7）。

</div>
</div>

<div class="warm small">

若缓发能谱 $\chi_{d,i}$ 与瞬发能谱不同，初始本征问题也要用 $(1-\beta)\chi_p+\sum_i\beta_i\chi_{d,i}$ 组装。单场稳态本征（`neutron_problem = eigenvalue`）的装配仍只用 $\chi_g$；耦合本征求解（含先驱核方程）已按 $\chi_{d,i}$ 处理，静态参考与漂移工况因此一致。

</div>

---

## A20. 输运边界：真空、镜面与白反射（教材6.4.1，式5.302—5.304）

真空只给入射方向 $\psi^{in}=0$；出射方向仍可携带泄漏。镜面反射翻转法向方向余弦、保留切向：
$$
\boxed{\boldsymbol\Omega^*=\boldsymbol\Omega-2(\boldsymbol\Omega\cdot\mathbf n)\mathbf n},
\qquad \psi_b(\boldsymbol\Omega)=\beta\psi_b(\boldsymbol\Omega^*).
$$

白反射把返回中子在入射半球各向同性化。镜面—白混合模型：
$$
\boxed{\psi_b(\boldsymbol\Omega)=\beta\left[(1-\alpha_w)\psi_b(\boldsymbol\Omega^*)
+\frac{\alpha_w}{\pi}\int_{\boldsymbol\Omega'\cdot\mathbf n>0}
(\boldsymbol\Omega'\cdot\mathbf n)\psi_b(\boldsymbol\Omega')d\Omega'\right]}.
$$

<div class="box small">

归一化 $1/\pi$ 来自半球偏流积分 $\int_{\Omega\cdot n<0}|\Omega\cdot n|d\Omega=\pi$，保证 $\beta=1$ 时入射与出射总偏流相等。离散实现必须使用相同方向权重计算分子和分母，不能对所有出射方向做不带权平均。周期边界则映射到配对边界，不等于一般零梯度。

</div>

---

## A21. 扩散边界：由 $P_1$ 偏流得到 Marshak/Robin（教材6.4.2，式5.305—5.306）

把 $\psi=(\phi_b+3\boldsymbol\Omega\cdot\mathbf J)/(4\pi)$ 分别对出射和入射半球积分：
$$
\boxed{J^+=\frac{\phi_b}{4}+\frac{J_n}{2},\qquad
J^-=\frac{\phi_b}{4}-\frac{J_n}{2}},
\qquad J_n=J^+-J^-.
$$

- Marshak 真空：$J^-=0\Rightarrow J_n=\phi_b/2$；
- 返照系数 $\beta=J^-/J^+$：解得
$$
\boxed{J_n=\gamma\phi_b,\qquad \gamma=\frac12\frac{1-\beta}{1+\beta}}.
$$

$\beta=0$ 回到真空，$\beta=1$ 给出零净流反射。

<div class="warm small">

Mark 条件从特定离散方向求积得到，常见 $S_2$ 对应 $\gamma=1/\sqrt3$；外推边界则令 $\phi$ 在 $d_{ex}$ 处为零，$0.7104\lambda_{tr}$ 与 Marshak 近似 $2D$ 不是同一模型。直接在真实表面令 $\phi_b=0$ 通常过强抑制泄漏，不能把它当通用真空条件。

</div>

---

## A22. 偏流图像：边界上出去多少、进来多少（教材6.4.2）

![h:320 扩散边界的入射与出射偏流](../figures/chap6/nfvm-05-boundary-partial-current.svg)

<div class="box small">

扩散近似只知道 $\phi$ 与净流 $J_n$，但边界条件是对**入射**中子给的。$J^\pm=\phi_b/4\pm J_n/2$ 把两者联系起来：真空 $J^-=0$，反射 $J^-=J^+$，返照 $J^-=\beta J^+$，外源入射 $J^-=\bar J^-$。

</div>

---

## A23. Robin 边界的 FVM 消元与入射偏流（教材6.4.3，式5.307—5.308）

两点扩散流与 Robin 条件联立：
$$
J_n=\frac{D_P}{d_{Pb}}(\phi_P-\phi_b)=\gamma\phi_b
\Longrightarrow
\boxed{\phi_b=\frac{D_P\phi_P}{D_P+\gamma d_{Pb}},\qquad
J_n=G_b\phi_P,\quad G_b=\frac{D_P\gamma}{D_P+\gamma d_{Pb}}}.
$$

给定独立入射偏流 $\bar J^-$ 时，由 $\bar J^-=\phi_b/4-J_n/2$ 得 $J_n=\phi_b/2-2\bar J^-$。再与两点通量联立：
$$
\phi_b=\frac{2D_P\phi_P+4d_{Pb}\bar J^-}{2D_P+d_{Pb}},
$$
$$
\boxed{J_n=G_b\phi_P-H_b\bar J^-,\qquad
G_b=\frac{D_P}{2D_P+d_{Pb}},\qquad H_b=\frac{4D_P}{2D_P+d_{Pb}}}.
$$

**自检：** 均匀各向同性 $\phi_P=\phi_0$ 且 $\bar J^-=\phi_0/4$ 时 $J_n=0$，因子4不可遗漏。$A_bG_b$ 进入外边界对角项，独立入射使右端增加 $A_bH_b\bar J^-$。材料内部界面则继续用通量与净流连续，而非只令标量通量相等。

---

## A24. 源项组装：谁进右端、用哪一次的值（教材6.5.1，式5.309—5.310）

**扩散（按群）**
$$
S_{g,P}=\sum_{g'\ne g}\Sigma_{s,g'\to g}\phi_{g',P}+\frac{\chi_g}{k_{\mathrm{eff}}}\sum_{g'}\nu\Sigma_{f,g'}\phi_{g',P}+Q_{g,P}
$$

**$S_N$（按方向和群，含 $P_1$ 散射）**
$$
q_{g,m}=\frac1{4\pi}\sum_{g'}\left[\Sigma_{s0,g'\to g}\phi_{g'}+3\Sigma_{s1,g'\to g}\boldsymbol\Omega_m\cdot\mathbf J_{g'}\right]
+\frac{\chi_g}{4\pi k_{\mathrm{eff}}}\sum_{g'}\nu\Sigma_{f,g'}\phi_{g'}+Q_{g,m}
$$

| 右端的项 | 本组是否出现 | 取哪次的值 |
|---|---|---|
| 群内散射 | $S_N$ 有；扩散已并入移除截面 $\Sigma_r$ | 源迭代的上一次 |
| 群间散射 | 有 | Gauss–Seidel 取最新 |
| 裂变 | 有 | 幂迭代的上一次 |
| 缓发源 $\chi_{d,i}\lambda_iC_i$ | 仅瞬态与随流先驱核 | 隐式消元或步内迭代 |

<div class="warm small">

常见错误：散射矩阵的源群/目标群写反；漏写或重复 $4\pi$；扩散里把群内散射又加到右端。

</div>

---

## A25. 固定源、输运扫描与散射源迭代（教材6.5.2—6.5.3，式5.311—5.312）

冻结散射、裂变和边界耦合源：
$$
\boxed{\mathsf T_{g,m}\boldsymbol\psi_{g,m}=\mathbf q_{g,m}
\quad\text{或}\quad \mathsf T_g\boldsymbol\phi_g=\mathbf q_g}.
$$

- 无循环依赖可用上游扫描；中小规模可复用稀疏 LU；非对称群耦合用 GMRES/BiCGStab；对称正定扩散可用 CG；椭圆扩散可用多重网格预条件。
- 内迭代容差应随外残差收紧，最后必须检查真实方程残差。

源迭代：
$$
\boxed{\mathsf T\boldsymbol\Psi^{(r+1/2)}
=\mathsf S\boldsymbol\Psi^{(r)}+\frac1k\mathsf F\boldsymbol\Psi^{(r)}+\mathbf q}.
$$

单群无限均匀介质中，误差满足 $\delta\phi^{(r+1)}=c\delta\phi^{(r)}$，$c=\Sigma_s/\Sigma_t$；强散射 $c\to1$ 时收敛极慢。

多群只有向下散射时可按能量单向扫描；向上散射要求群间迭代或完整块求解。日志中应区分群内线性迭代、群间散射迭代、角通量源迭代和裂变外迭代。

---

## A26. $k$ 幂迭代、优势比与高阶模态（教材6.5.4，式5.313—5.315）

给定正初始通量和 $k^{(0)}$：
$$
\boxed{\mathsf A\mathbf x^{(l+1)}=\frac1{k^{(l)}}\mathsf F\mathbf x^{(l)}},
\qquad
\boxed{k^{(l+1)}=k^{(l)}\frac{\mathcal P_{l+1}}{\mathcal P_l}}.
$$

每次更新后可重新归一化通量，防止过大或过小，但不改变本征值。方向权重和 $\chi_g$ 归一化必须一致，完整 $S_N$ 裂变源不能直接重复累加角通量而多出 $4\pi$。

把初值按本征模展开，高阶误差渐近按
$$
\boxed{\mathrm{DR}^l=\left|\frac{k_1}{k_0}\right|^l}
$$
衰减。DR 越接近1，幂迭代越慢，也越需关注空间功率倾斜和谐波。

联合收敛指标：
$$
\eta_k=\frac{|k^{(l+1)}-k^{(l)}|}{k^{(l+1)}},\qquad
\eta_R=\frac{\|\mathsf A\mathbf x-k^{-1}\mathsf F\mathbf x\|_2}{\|k^{-1}\mathsf F\mathbf x\|_2+\varepsilon},\qquad
\eta_x=\|\widetilde{\mathbf x}^{(l+1)}-\widetilde{\mathbf x}^{(l)}\|_\infty.
$$

只看 $k$ 尾数不够：$k$ 可能先稳定，裂变源形状仍在漂移。Rayleigh–Ritz/Arnoldi 可同时求高阶模态并直接给出 DR。

---

## A27. DSA：为什么加速却不改变高阶解（教材6.5.5，式5.316）

真实输运方程与半步源迭代解相减，可得到误差方程。用低阶扩散算子近似长波修正：
$$
\boxed{\mathsf A_D\delta\boldsymbol\phi
=\mathsf S_D(\boldsymbol\phi^{(r+1/2)}-\boldsymbol\phi^{(r)})},
$$
$$
\boxed{\boldsymbol\Psi^{(r+1)}
=\boldsymbol\Psi^{(r+1/2)}+\mathsf L^\dagger\delta\boldsymbol\phi}.
$$

$\mathsf L^\dagger$ 把标量修正提升回角通量或角矩。收敛时 $\boldsymbol\phi^{(r+1/2)}=\boldsymbol\phi^{(r)}$，所以 $\delta\boldsymbol\phi=0$，最终仍是原高阶 $S_N$ 不动点。

<div class="warm small">

**一致离散是稳定加速的前提。** 高阶部分用菱形差分、DG 或特殊边界，低阶部分却直接套连续 $P_1$ 系数，可能在粗网格强散射极限下发散。验证应比较“相同最终通量 + 更少源迭代”，而不是把 DSA 当成新的物理近似。

</div>

---

## A28. 空间格式：正性、有界性与射线效应（教材6.6.1，式5.317—5.318）

**迎风是 M 矩阵。** 非对角元 $-a_N\le0$，并由 $\sum_fA_f\mathbf n_f=\mathbf 0$ 得
$$
\boxed{a_{P,g,m}-\sum_Na_{N,g,m}=V_P\Sigma_{t,g,P}\ge0}
$$
矩阵按行对角占优（邻接入流边界时严格占优），源和入流非负则解非负。真空单元因出射面使 $a_P>0$，仍可解。

<div class="cols3 small">
<div class="card">

**菱形差分**
要求 $\tau=\Sigma_th/|\mu|\le2$。掠射方向 $|\mu|$ 小，网格不粗也可能出负值。

</div>
<div class="card">

**二阶受限格式**
靠限制器保持有界；负通量直接截零会破坏粒子收支。

</div>
<div class="card">

**射线效应**
是**角度**离散误差：加密空间网格反而使条纹更清楚，要提高求积阶数。

</div>
</div>

---

## A29. 时间步：稳定不等于准确（教材6.6.2，式5.319—5.320）

![h:275 三种放大因子随 z 的变化](../figures/chap6/nfvm-06-time-amplification.svg)

$$
R_{BE}(z)=\frac1{1-z},\qquad R_{CN}(z)=\frac{1+z/2}{1-z/2},\qquad z=\lambda\Delta t
$$

<div class="columns small">
<div class="box">

**显式不可行：** CFL 限制由中子速度决定，厘米网格上 $\Delta t\sim10^{-5}\!-\!10^{-9}$ s。
**隐式：** 衰减模态无条件稳定，但 CN 在 $z<-2$ 时放大因子变号，数值解交替振荡。

</div>
<div class="warm">

**增长模态** $z>0$：BE 分母 $1-z$ 可能趋零。瞬发超临界时须 $\Delta t\ll\Lambda/(\rho-\beta)$。任何瞬态结果都做步长减半试验。

</div>
</div>

---

## A30. 源迭代的 Fourier 分析与 DSA（教材6.6.3，式5.321—5.322）

![h:260 源迭代与 DSA 的误差放大因子](../figures/chap6/nfvm-07-source-iteration-spectrum.svg)

$$
\omega_{SI}(\lambda)=c\,\frac{\arctan\lambda}{\lambda},\quad\rho_{SI}=c=\frac{\Sigma_s}{\Sigma_t};
\qquad\rho_{DSA}\le0.2247\,c
$$

<div class="box small">

源迭代最慢的是**长波误差**（$\lambda\to0$），而这正是扩散近似最准的部分，所以用扩散方程修正最有效。0.2247 这个界以扩散算子与输运离散**一致**为前提；本项目的离散并非严格一致，实际加速比依问题而定（Reed：135 → 73 次）。

</div>

---

## A31. 反应性、功率归一化与独立粒子平衡（教材6.7.1—6.7.2）

$$
\boxed{\rho=\frac{k-1}{k}=1-\frac1k},\qquad 1\ \mathrm{pcm}=10^{-5}.
$$

文献中的“pcm 本征值差” $10^5(k-k_{ref})$ 与严格反应性差 $10^5(1/k_{ref}-1/k)$ 略有不同，报告时要注明。

区域反应率和热功率：
$$
R_{x,j}=\int_{V_j}\!\int_0^\infty\Sigma_x\phi\,dE\,dV,
\qquad P_{th}=\int_V\!\int_0^\infty\kappa\Sigma_f\phi\,dE\,dV.
$$

本征向量幅值任意，目标功率归一化：
$$
\boxed{c_P=\frac{P_{target}}{P_{th}},\qquad \boldsymbol\Phi\leftarrow c_P\boldsymbol\Phi},
$$
不改变 $k$ 和相对通量形状。

独立平衡：
$$
\boxed{\varepsilon_B=\frac{\mathcal P_f}{k}-\mathcal A-\mathcal L},
\qquad k_{balance}=\frac{\mathcal P_f}{\mathcal A+\mathcal L}.
$$

固定外源问题还应加入外源和入射项，不能把此时的简单比值直接当本征值。功率误差可同时报 AVG、RMS 和 MRE；Monte Carlo 参考值还应附统计置信区间。

---

<style scoped>section{font-size:21.5px}</style>

## A32. 伴随、动力学参数与一阶微扰（教材6.7.3，式5.328—5.330）

离散转置伴随：
$$
\boxed{\mathsf A^T\boldsymbol\Phi^\dagger=\frac1{k^\dagger}\mathsf F^T\boldsymbol\Phi^\dagger}.
$$

左乘正问题 $\boldsymbol\Phi^T$ 或直接比较标量内积，可得 $k^\dagger=k$。非对称 FVM/$S_N$ 通常直接转置实际离散矩阵，才能同时包含正确的边界和权重。

伴随加权参数：
$$
\boxed{\beta_{\mathrm{eff},i}=\frac{(\boldsymbol\Phi^\dagger)^T\mathsf F_{d,i}\boldsymbol\Phi}{(\boldsymbol\Phi^\dagger)^T\mathsf F\boldsymbol\Phi}},
\qquad
\boxed{\Lambda_{\mathrm{eff}}=\frac{(\boldsymbol\Phi^\dagger)^T\mathsf M_v\boldsymbol\Phi}{(\boldsymbol\Phi^\dagger)^T\mathsf F\boldsymbol\Phi}}.
$$

微扰 $\mathsf A\to\mathsf A+\delta\mathsf A$、$\mathsf F\to\mathsf F+\delta\mathsf F$，展开并左乘 $(\boldsymbol\Phi^\dagger)^T$。伴随关系使含 $\delta\boldsymbol\Phi$ 的项抵消：
$$
(\boldsymbol\Phi^\dagger)^T\delta\mathsf A\boldsymbol\Phi
\approx\frac1k(\boldsymbol\Phi^\dagger)^T\delta\mathsf F\boldsymbol\Phi
-\frac{\delta k}{k^2}(\boldsymbol\Phi^\dagger)^T\mathsf F\boldsymbol\Phi.
$$

整理：
$$
\boxed{\frac{\delta k}{k}\approx
\frac{(\boldsymbol\Phi^\dagger)^T(\delta\mathsf F-k\delta\mathsf A)\boldsymbol\Phi}
{(\boldsymbol\Phi^\dagger)^T\mathsf F\boldsymbol\Phi}}.
$$

大扰动或强局部扰动会改变通量形状，应重新求解。

---

## A33. 离散收敛、功率误差与不确定度（教材6.7.4）

三级等比加密解 $Q_h,Q_{h/2},Q_{h/4}$ 的观测阶：
$$
\boxed{p_{obs}\approx\frac{\ln|(Q_h-Q_{h/2})/(Q_{h/2}-Q_{h/4})|}{\ln2}}.
$$

前提是进入渐近区，且内迭代误差远小于相邻网格解之差。$S_N$ 还要独立细化方向数，瞬态还要独立减小 $\Delta t$。

棒功率百分误差 $e_j=100(p_j-p_j^{ref})/p_j^{ref}$：
$$
\mathrm{AVG}=\frac1N\sum_j|e_j|,\qquad
\mathrm{RMS}=\sqrt{\frac1N\sum_je_j^2},\qquad
\mathrm{MRE}=100\frac{\sum_j|p_j-p_j^{ref}|}{\sum_jp_j^{ref}}.
$$

<div class="box small">

建议分四层报告：**线性求解误差、外迭代误差、离散误差、模型与核数据误差**。使用 Monte Carlo 参考解时再增加统计误差，并检查裂变源是否收敛。空间、角度、能群、时间和核数据不确定度不能靠一次“网格无关性”试验全部排除。

</div>

---

## A34. 经典基准、实施流程与常见错误（教材6.8—6.9）

| 基准 | 首要检验 | 容易误判 |
|---|---|---|
| Reed / IAEA / Takeda | 多材料输运、扩散本征值、三维控制棒与区域通量 | 混用材料分区、参考版本，或把扩散参考当输运真值 |
| TWIGL / LRA | 两群动力学、先驱核、热反馈与峰值时刻 | 只比较终态，忽略时间步内残差 |
| Kobayashi / dog-leg | 真空通道、射线效应、方向收敛 | 用扩散模型，或把空腔严格置零 |
| C5G7 / C5G7-TD | 七群棒分辨功率、空间—角度—时间耦合 | 混用原始三维与扩展控制棒结果；未说明 Phase/Part 和数据版本 |

C5G7 原始规格二维参考 $k=1.186550$、三维 $k=1.183810$，应同时注明 Monte Carlo 统计不确定度。当前项目的 `lattice_s8` 是二维微缩棒分辨演示，不与完整 C5G7 混称。

<div class="tiny warm">

**实施流程：** 核对单位/群索引/$\chi$/散射方向 → 构造网格与上游依赖 → 选模型、求积、空间/时间格式 → 组装矩阵和边界 → 固定源扫描或本征幂迭代 → 瞬态通量—先驱核耦合 → 独立粒子/功率平衡 → 分别做空间、角度、时间和基准验证。常见错误：漏/重 $4\pi$、用 $\Sigma_a$ 代替 $\Sigma_r$、瞬态保留 $1/k$、材料界面用算术平均 $D$、真空令所有方向为零、只按 $k$ 尾数判断收敛、不一致 DSA、负通量直接截零、忘记功率归一化。

</div>

---

<!-- _class: divider -->
<!-- _paginate: false -->

# Track B · 中子—热—流耦合

## 教材第9章：交换什么 → 解什么 → 怎样离散和传递 → 按什么顺序迭代

---

## B1. 耦合链条与交换变量（教材9.1）

![h:500 MSR与PWR的中子热流耦合路径](../figures/chap6-3-neutron-heat-flow-sketch.svg)

---

## B2. 谁向谁传递什么（教材9.1.2—9.1.3）

| 方向 | 变量 | MSR | PWR |
|---|---|---|---|
| 中子 → 热工 | 裂变功率密度 $q'''$ | 同一区域单元热源 | 燃料固体；少量直接加热冷却剂 |
| 热工 → 中子 | $T_f$、$T_m$、$\rho/\rho_0$ | 盐温、盐密度 | 固体网格与冷却剂网格 |
| 流场 → 中子 | 面体积通量 $F_f$、$\nu_t$ | 先驱核对流扩散 | 不需要 |
| 固体 ↔ 流体 | 界面温度与热流 | 无 | 包壳—水 CHT |

<div class="box small">

功率 ↑ → 温度 ↑、密度 ↓ → 吸收与泄漏关系改变 → 反应性 ↓ → 功率回落。耦合解要求功率、温度、密度、截面**同时**自洽。

</div>

<div class="warm">

**稳态：** 给定总功率，求相容的温度、流场和 $k_{\mathrm{eff}}$。**瞬态：** 从临界稳态出发，功率本身是未知量，只在初始时刻做一次 $1/k_0$ 归一化。

</div>

---

## B3. 各子问题解什么方程（教材9.2.1—9.2.2，式9.1—9.4）

**中子：多群扩散本征（或瞬态）问题，截面随当地状态变化**
$$
-\nabla\cdot(D_g\nabla\phi_g)+\Sigma_{r,g}\phi_g-\sum_{g'\ne g}\Sigma_{s,g'\to g}\phi_{g'}=\frac{\chi_g}{k_{\mathrm{eff}}}\sum_{g'}\nu\Sigma_{f,g'}\phi_{g'},
\qquad q'''=\sum_g\kappa\Sigma_{f,g}\phi_g,\quad\int_Vq'''dV=P_{target}
$$

**流体：不可压 Boussinesq + 核热源**
$$
\nabla\cdot\mathbf U=0,\qquad
\rho_0\big(\partial_t\mathbf U+\nabla\cdot(\mathbf{UU})\big)=-\nabla P+\nabla\cdot(\mu_{\mathrm{eff}}\nabla\mathbf U)-\rho_0\beta_T(T-T_{ref})\,\mathbf g
$$
$$
\rho_0c_p\big(\partial_tT+\nabla\cdot(\mathbf UT)\big)=\nabla\cdot(k_{th}\nabla T)+q'''-\gamma(T-T_{sink})
$$

**固体燃料与包壳：** $\rho c_p\,\partial_tT=\nabla\cdot(k_s\nabla T)+q'''$

<div class="box small">

$-\gamma(T-T_{sink})$ 是均匀体冷源，在 MSR 算例中代替堆外换热器。稳态问题给定功率求 $k_{\mathrm{eff}}$；瞬态问题功率本身是未知量，只在初始时刻做一次 $1/k_0$ 归一化。

</div>

---

## B4. 截面反馈模型（教材9.2.3，式9.5—9.6）

<div class="columns small">
<div class="card">

### MSR：对数多普勒 + 密度缩放
燃料即冷却剂，$r=\rho/\rho_0=1-\beta_T(T-T_{ref})$
$$
\Sigma_x=r\left[\Sigma_{x,0}+\alpha_x\ln\frac{T}{T_0}\right]
$$
$$
D_g=\frac1r\left[D_{g,0}+\alpha_{D,g}\ln\frac{T}{T_0}\right]
$$

</div>
<div class="card">

### PWR：线性反馈
任一截面或扩散系数 $X$
$$
X=X_0+\alpha_X^{D}\big(\sqrt{T_f}-\sqrt{T_{f,0}}\big)
$$
$$
+\,\alpha_X^{T}(T_m-T_{m,0})+\alpha_X^{\rho}(r-1)
$$
本章算例：燃料只有多普勒项；水只有密度项，$\alpha_\Sigma^\rho=\Sigma_0$，$\alpha_D^\rho=-D_0$（$D_0/r$ 的一阶近似）。

</div>
</div>

<div class="box small">

更新后要重新合成 $\Sigma_{t,g}=\Sigma_{a,g}+\sum_{g'}\Sigma_{s,g\to g'}$。反馈必须**逐单元**更新：只用全局平均温度会丢失功率倾斜。

</div>

---

## B5. 液态燃料：先驱核随流（教材9.2.5，式9.7—9.8）

$$
\boxed{\partial_tC_i+\nabla\cdot(\mathbf UC_i)-\nabla\cdot(D_{\mathrm{eff}}\nabla C_i)+\lambda_iC_i=\beta_i\sum_{g'}\nu\Sigma_{f,g'}\phi_{g'}},\qquad D_{\mathrm{eff}}=D_C+\frac{\nu_t}{Sc_t}
$$

壁面法向速度为零且 $\partial C_i/\partial n=0$；稳态本征问题中右端乘 $1/k_{\mathrm{eff}}$。中子方程的裂变源拆成两部分：
$$
S_g^{fis}=(1-\beta)\chi_g\sum_{g'}\nu\Sigma_{f,g'}\phi_{g'}+\sum_i\chi_{d,i,g}\lambda_iC_i
$$

<div class="columns small">
<div class="box">

**为什么损失反应性：** 流动把缓发中子“搬”到通量和重要度较低处再发射，有效缓发份额下降。$\lambda_i$ 小的长寿命组走得最远。

</div>
<div class="card">

本章算例为层流且 $D_C=0$，故 $D_{\mathrm{eff}}=0$：先驱核只有对流和衰变。

</div>
</div>

---

## B6. 先驱核的有限体积离散（教材9.3.1，式9.9—9.10）

$F_f$ 为向外体积通量（直接取流动求解器满足连续性的面通量），$G_f=D_{\mathrm{eff},f}A_f/d_{PN}$，一阶迎风（默认；MSR 算例用二阶中心格式 `precursor_scheme = central`，不再是 M 矩阵）：
$$
\boxed{\Big[V_P\lambda_i+\sum_f\big(\max(F_f,0)+G_f\big)\Big]C_{i,P}-\sum_f\big[\max(-F_f,0)+G_f\big]C_{i,N}=V_P\beta_iF_P^{fis}}
$$

<div class="columns small">
<div class="card">

**对角占优**
$\sum_fF_f=0\Rightarrow a_P-\sum a_N=V_P\lambda_i>0$
严格对角占优的 M 矩阵，$C_i\ge0$。

</div>
<div class="card">

**总量恒等式**（全域求和，内部通量抵消）
$$
\lambda_i\sum_PV_PC_{i,P}=\beta_i\sum_PV_PF_P^{fis}
$$

</div>
</div>

<div class="warm small">

流动**只改变先驱核的分布，不改变总衰变率**——这是检查实现的首要恒等式。用单元速度插值代替面通量会使它失效；当前实现要求流场与中子场同网格。

</div>

---

## B7. 含先驱核的本征迭代与瞬态步（教材9.3.2—9.3.3，式9.11—9.13）

<div class="columns small">
<div class="card">

### 稳态：幂迭代中插入先驱核
(a) $(\mathsf T_C+\lambda_i\mathsf V)\widetilde{\mathbf C}_i=\mathsf V\beta_i\mathbf F^{fis}(\boldsymbol\Phi^{(l)})$

(b) $\mathsf A\boldsymbol\Phi^{(l+1)}=\dfrac{1}{k^{(l)}}\Big[(1-\beta)\mathsf F\boldsymbol\Phi^{(l)}+\sum_i\mathsf D_i\widetilde{\mathbf C}_i\Big]$

(c) $k^{(l+1)}=k^{(l)}\,\mathcal P_{l+1}/\mathcal P_l$

收敛后归一化功率，令 $\mathbf C_i=\widetilde{\mathbf C}_i/k$。

</div>
<div class="card">

### 瞬态：后向 Euler
$$
\Big(\tfrac{\mathsf M_v}{\Delta t}+\mathsf A-(1-\beta)\mathsf F\Big)\boldsymbol\Phi^{n+1}
$$
$$
=\tfrac{\mathsf M_v}{\Delta t}\boldsymbol\Phi^n+\sum_i\mathsf D_i\mathbf C_i^{n+1}
$$
$$
\Big[\mathsf V\big(\tfrac1{\Delta t}+\lambda_i\big)+\mathsf T_C\Big]\mathbf C_i^{n+1}
$$
$$
=\tfrac{\mathsf V}{\Delta t}\mathbf C_i^n+\mathsf V\beta_i\mathbf F^{fis}(\boldsymbol\Phi^{n+1})
$$
两式交替至通量相对变化 $<10^{-9}$（最多20次）。

</div>
</div>

<div class="box small">

固体燃料先驱核不耦合单元，直接用式（5.299）消元。每次更新截面都要保留初始因子 $1/k_0$。

</div>

---

## B8. 非匹配网格的守恒体映射（教材9.3.4，式9.14—9.16）

![h:265 两套网格单元重叠与两种映射算子](../figures/chap9/fig9-01-volume-mapping.svg)

<div class="columns small">
<div class="card">

重叠面积 $A_{ts}$ 由 Sutherland–Hodgman 裁剪求得。
**功率密度**按目标体积归一：$q_t=\dfrac1{V_t}\sum_sA_{ts}q_s$
**温度、密度比**按重叠面积归一：$T_t=\dfrac{\sum_sA_{ts}T_s}{\sum_sA_{ts}}$

</div>
<div class="warm">

**守恒条件：** 源单元被完全覆盖 $\sum_tA_{ts}=V_s$，则
$$
\sum_tV_tq_t=\sum_sV_sq_s .
$$
覆盖不全会丢功率；整体缩放只修总量，不修分布。

</div>
</div>

---

## B9. 包壳—冷却剂界面的守恒 CHT（教材9.3.5，式9.17—9.18）

固体单元 $j$ 与流体单元 $i$ 的重叠长度 $\ell_{ij}$，单侧导热系数 $h=k/\delta$，接触热阻 $R_c$。每个重叠段是三个热阻串联：
$$
\boxed{Q_{ij}=\ell_{ij}\,\frac{\widetilde T_{f,i}-\widetilde T_{s,j}}{1/h_{f,i}+1/h_{s,j}+R_c}}
$$
两侧面温度由各自收到的总热量反推（$\widetilde T$ 为含非正交修正的边界单元温度）：
$$
T_{f,i}^{\Gamma}=\widetilde T_{f,i}-\frac{\sum_jQ_{ij}}{A_ih_{f,i}},\qquad
T_{s,j}^{\Gamma}=\widetilde T_{s,j}+\frac{\sum_iQ_{ij}}{A_jh_{s,j}}
$$

<div class="columns small">
<div class="box">

同一个 $Q_{ij}$ 一侧流出、另一侧流入，**守恒是构造出来的**。匹配网格且 $R_c=0$ 时退化为 $T_\Gamma=(h_fT_f+h_sT_s)/(h_f+h_s)$。

</div>
<div class="warm">

面温度经 Aitken 松弛后才施加给两侧，迭代收敛前实际热流可能不平衡，必须单独监控。

</div>
</div>

---

## B10. MSR 稳态：Aitken 外迭代（教材9.4.1—9.4.2，式9.19）

<div class="c55">
<div>

![h:450 熔盐堆稳态耦合外迭代流程](../figures/chap9/fig9-02-msr-steady.svg)

</div>
<div class="small">

定点问题 $\mathbf q=\mathcal G(\mathbf q)$，残差 $\mathbf r^k=\mathcal G(\mathbf q^k)-\mathbf q^k$
$$
\mathbf q^{k+1}=\mathbf q^k+\omega_k\mathbf r^k
$$
$$
\omega_k=-\omega_{k-1}\frac{\mathbf r^{k-1}\cdot\Delta\mathbf r}{\|\Delta\mathbf r\|^2}\in[0.15,\,1.2]
$$

**四个判据同时满足**
- $\lvert\Delta k\rvert<10^{-7}$
- 功率残差 $<10^{-7}$
- 温度变化 $<10^{-7}$
- 能量不平衡 $<10^{-4}$

<div class="box">

$k$ 往往最先稳定；能量判据能发现流场内迭代不足造成的假收敛。

</div>

</div>
</div>

---

## B11. MSR 瞬态：回滚式子迭代（教材9.4.3）

<div class="c55">
<div>

![h:450 瞬态时间步内的保存读取回滚推进检查](../figures/chap9/fig9-03-msr-transient.svg)

</div>
<div class="small">

每次子迭代都从**同一个 $t^n$ 状态**推进。

**两个顺序不能颠倒**
- **先读取、后回滚**：否则读到的又是 $t^n$ 温度，退化为显式时间滞后；
- **先回滚、后推进**：否则从上一次子迭代结果再走一步，时间前进了两次。

<div class="box">

当前实现只检查功率相对变化 $<10^{-6}$，不做松弛；本章算例最多12次，实际平均约5次。

</div>

</div>
</div>

---

## B12. PWR 稳态：三个求解器（教材9.4.4）

<div class="c55">
<div>

![h:455 压水堆三求解器内外层耦合流程](../figures/chap9/fig9-04-pwr-loop.svg)

</div>
<div class="small">

1. 固体温度 → $T_f$；水温、密度比 → $T_m,r$，映射到中子网格；
2. 解 $k_{\mathrm{eff}}$，归一化线功率，Aitken；
3. 97.5% 功率守恒映射到固体，2.5% 按高度分40段给水；
4. 内层 CHT：界面温度最大变化 $<10^{-8}$ K 且热流不平衡 $<10^{-4}$；
5. 外层：$\lvert\Delta k\rvert<10^{-7}$ 且功率残差 $<10^{-7}$。

<div class="warm">

外层没有单独的温度判据，温度收敛靠功率残差间接保证。

</div>

</div>
</div>

---

## B13. 绝热腔的平均温度解析不变量（教材9.5.1）

CNRS 2D 腔体四壁无滑移且绝热，稳态能量方程含裂变热与均匀体冷源：
$$
\nabla\cdot(\rho c_p\mathbf U T)=\nabla\cdot(k\nabla T)+q'''-\gamma(T-T_{\mathrm{ref}}).
$$

对整个腔体积分并应用散度定理：
$$
\int_{\partial\Omega}\rho c_pT\mathbf U\cdot\mathbf n\,d\Gamma
=\int_{\partial\Omega}k\nabla T\cdot\mathbf n\,d\Gamma
+\int_\Omega q'''\,dV-\gamma\int_\Omega(T-T_{\mathrm{ref}})dV.
$$

无滑移使左端为零，绝热使右端导热边界项为零，因此
$$
0=P_{\mathrm{tot}}-\gamma V(T_{\mathrm{mean}}-T_{\mathrm{ref}}).
$$

整理：
$$
\boxed{T_{\mathrm{mean,exact}}=T_{\mathrm{ref}}+\frac{P_{\mathrm{tot}}}{V\gamma}
=900+\frac{P_{\mathrm{tot}}}{4\times10^6}\ \mathrm K}.
$$

**意义：** 层流、自然对流或混合对流都会改变最高温度和流场，但不能改变这个全局能量约束。它是核热流耦合能量映射是否正确的高效检查。

---

## B14. 调试顺序与常见错误（教材9.6）

| 步 | 做法 | 应当成立 |
|---|---|---|
| 1 | 关闭反馈，单独跑中子 | $k$、功率形状与单场一致 |
| 2 | 给定均匀热源，单独跑热工 | 能量平衡闭合 |
| 3 | 只做一次功率映射 | 前后总功率相同 |
| 4 | 静止流场开先驱核输运 | 回到 $C_i=\beta_iF^{fis}/\lambda_i$ |
| 5 | 打开流动 | 总衰变率不变，反应性下降 |
| 6 | 打开反馈做稳态耦合 | 收敛判据与解析不变量同时满足 |
| 7 / 8 | 无扰动瞬态 / 加扰动 | 功率不变 / 步长减半结果稳定 |

<div class="warm small">

**常见错误：** 功率与温度用同一种映射归一化；先驱核对流用单元速度插值；更新截面时覆盖掉 $1/k_0$；先回滚再读取流场；只看 $\Delta k$ 判敛；把标定值或守恒量当验证结果。

</div>

---

<!-- _class: divider -->
<!-- _paginate: false -->

# 40组计算逐项读懂

## 28组独立中子学 + 9组CNRS MSFR + 3组PWR N–TH

---

## C1. 算例地图与复现命令

| 组别 | 数量 | 算例 | 命令 |
|---|---:|---|---|
| 基础输运/扩散与边界 | 11 | 衰减5、临界1、扩散与边界5 | `make validate-neutron` |
| 模态、DSA、IAEA、TWIGL | 9 | 模态2、Reed2、IAEA3、TWIGL2 | 同上 |
| 栅元、组件、屏蔽 | 8 | 栅元3、组件1、Dog-leg4 | 同上 |
| CNRS 2D MSFR | 9 | Steps 0.2、1.1、1.2、1.3、1.4四组、2.1 | `make validate-nth` |
| 2D PWR 单通道 | 3 | 无反馈、半功率、额定功率 | 同上 |

<div class="box">

每组结果先看三类量：**场分布**（$\phi$、功率、温度）、**积分守恒**（粒子、功率、热流）、**参考差异**（解析解、离散精确解或文献值）。

</div>

---

## C2. 纯吸收衰减：5组计算

纯吸收理论解为 $\psi(x)=\psi_{\mathrm{in}}e^{-\Sigma_tx/|\mu|}$。前3组用一阶迎风，后2组用二阶受限 MUSCL。

| 算例 | 怎样计算 | 相对 $L_2$ | 粒子平衡 |
|---|---|---:|---:|
| `attenuation_16` | 四边形 $16$ 分段，迎风 | $3.4146\times10^{-2}$ | $1.59\times10^{-15}$ |
| `attenuation_64` | 同问题加密到 $64$，迎风 | $9.0059\times10^{-3}$ | $8.31\times10^{-17}$ |
| `attenuation_triangles` | 三角形网格，迎风 | $9.8728\times10^{-3}$ | $1.66\times10^{-16}$ |
| `attenuation_ho_16` | $16$ 分段，MUSCL | $4.9181\times10^{-3}$ | $8.30\times10^{-17}$ |
| `attenuation_ho_64` | $64$ 分段，MUSCL | **$6.9978\times10^{-4}$** | $9.96\times10^{-16}$ |


![h:235 迎风与MUSCL衰减对比](../../validation/figures/neutron_attenuation.svg)


<div class="tiny box">

迎风网格比 $16\to64$ 的收敛阶约 $0.961$；MUSCL 在细网上误差约为同网格迎风的 $1/13$，而粒子收支仍接近机器精度。

</div>

---

## C3. 均匀临界与多群扩散：4组计算

| 算例 | 怎样计算与比较 | 当前结果 |
|---|---|---|
| `sn_critical` | 全反射均匀 $S_N$，无泄漏；精确 $k=\nu\Sigma_f/\Sigma_a=1.2$ | $k=1.2000000000$；通量 $L_2=9.69\times10^{-14}$ |
| `diffusion_16` | 单群 $16\times16$；与同离散精确本征解比较 | $k=1.0640421394$；$L_2=1.00\times10^{-13}$ |
| `diffusion_32` | 加密到 $32\times32$；同时比较连续扩散参考 | $k=1.0616039328$；连续参考 $1.0607926373$；阶 $2.0019$ |
| `diffusion_two_group` | 两群快→热散射，检查两群通量与 $k$ | $k=1.0061060454$；全场 $L_2=1.87\times10^{-13}$ |

<div class="columns small">
<div>


![h:215 单群扩散本征模](../../validation/figures/neutron_diffusion.svg)


</div>
<div>


![h:215 两群扩散本征模](../../validation/figures/neutron_two_group.svg)


</div>
</div>

---

## C4. Marshak 与入射偏流边界：2组计算

<div class="columns small">
<div class="card">

### `diffusion_marshak`
- 固定源扩散，真空 Marshak 边界 $J_n=\phi/2$；
- 与一维解析通量剖面比较；
- 相对 $L_2=\mathbf{1.1543\times10^{-4}}$；
- 粒子平衡残差 $1.20\times10^{-12}$。

</div>
<div class="card">

### `incident_current`
- 给定非零入射偏流 $\bar J^-=0.5$；
- 检验边界消元 $J_n=G_b\phi_P-H_b\bar J^-$ 中系数4；
- 相对 $L_2=\mathbf{4.1395\times10^{-5}}$；
- 粒子平衡残差 $1.70\times10^{-14}$。

</div>
</div>

<div class="columns">
<div>


![h:260 Marshak真空边界](../../validation/figures/neutron_diffusion_marshak.svg)


</div>
<div>


![h:260 入射偏流边界](../../validation/figures/neutron_incident_current.svg)


</div>
</div>

---

## C5. 高阶模态与微扰：2组计算

`modes_base` 在两群 $32\times32$ 方域一次求前4阶模态、伴随和动力学参数；`modes_perturbed` 将中心热群吸收增加 $\delta\Sigma_{a,2}=0.01$ 后重算。

| 模态 | 空间谐波 | 数值 $k$ | 与离散精确值差 |
|---:|---|---:|---:|
| 0 | (1,1) | 1.0061060454 | $5.33\times10^{-15}$ |
| 1 | (2,1) | 0.4323976754 | $3.44\times10^{-15}$ |
| 2 | (1,2) | 0.4323976754 | $3.33\times10^{-16}$ |
| 3 | (2,2) | 0.2754957910 | $1.22\times10^{-15}$ |

<div class="columns small">
<div class="box">

**伴随与动力学参数**：$k^\dagger=k_0$；$\beta_{\mathrm{eff}}=0.0026784261$，$\Lambda_{\mathrm{eff}}=2.666496\times10^{-7}$ s，均与解析伴随加权值一致。

</div>
<div class="warm">

**微扰 vs 重算**：一阶预测 $\delta k/k=-3.933944\times10^{-4}$；`modes_perturbed` 直接给出 $-3.931510\times10^{-4}$，差异 **0.062%**。扰动后 $k=1.0057104938$。

</div>
</div>

---

## C6. Reed 五区强非均匀问题：2组计算

同一 Reed $S_8$ 固定源问题包含强吸收、真空和强散射区，比较不开/开启 DSA。

| 算例 | 设置 | 源迭代次数 | 结果检查 |
|---|---|---:|---|
| `reed_s8_nodsa` | 不加速 | **135** | 得到未加速高阶 $S_8$ 参考解 |
| `reed_s8_dsa` | 开启扩散合成加速 | **73** | 与未加速通量最大差 $9.20\times10^{-11}$；平衡 $6.83\times10^{-15}$ |


![h:335 Reed五区S8与DSA](../../validation/figures/neutron_reed.svg)


<div class="box">

迭代减少约 **1.85×**，而两个最终解一致：DSA 改变达到不动点的速度，不改变高阶离散方程的答案。

</div>

---

## C7. IAEA 2D 压水堆：3组计算

<div class="c55">
<div class="tiny">

| 算例 | 计算 | $k_{\mathrm{eff}}$ 与结论 |
|---|---|---|
| `iaea2d_5cm` | 5 cm粗网格，964单元，求基模/高阶模/伴随 | $1.029240322$；比文献1.029585低34.5 pcm |
| `iaea2d_5cm_perturbed` | 粗网格中心控制棒吸收改变后重算 | $1.029315088$；用于检验一阶微扰 |
| `iaea2d_2p5cm` | 2.5 cm细网格，3856单元 | $1.029434490$；文献差15.1 pcm；峰因子1.5445 |

- Richardson 外推 $k=1.029499$，与文献差 **−8.6 pcm**；
- 第一高阶模态优势比约 $DR=0.9731$；
- 控制棒一阶微扰预测 $+7.06$ pcm，直接重算 $+7.26$ pcm，差异 **2.88%**；
- 同时计算6组缓发动力学参数 $\beta_{\mathrm{eff}}=0.006490$、$\Lambda_{\mathrm{eff}}=5.6651\times10^{-5}$ s。

</div>
<div>


![h:290 IAEA二维功率分布](../../validation/figures/neutron_iaea2d_power.svg)



![h:220 IAEA第一高阶模态](../../validation/figures/neutron_iaea2d_mode1.svg)


</div>
</div>

---

## C8. TWIGL 时空动力学：2组计算

先以 $k_0=0.913100533$（文献0.91321）标定初始临界，再分别施加吸收截面阶跃和0.2 s斜坡。阶跃取 $\Delta t=0.002$ s，斜坡取 $\Delta t=0.005$ s。

| 时刻 | `twigl_step`：BE阶跃 | 参考 | `twigl_ramp`：CN斜坡 | 参考 |
|---:|---:|---:|---:|---:|
| 0.1 s | 2.0608 | 2.061 | 1.3083 | 1.309 |
| 0.2 s | 2.0782 | 2.078 | 1.9590 | 1.960 |
| 0.3 s | 2.0956 | 2.095 | 2.0744 | 2.074 |
| 0.4 s | 2.1131 | 2.113 | 2.0917 | 2.092 |
| 0.5 s | 2.1308 | 2.131 | 2.1092 | 2.109 |


![h:215 TWIGL阶跃和斜坡功率响应](../../validation/figures/neutron_twigl.svg)


<div class="tiny box">

阶跃用后向 Euler、斜坡用二阶 Crank–Nicolson；先驱核均先隐式消元再代回通量方程。各采样时刻与文献差均不超过约 **0.05%**。

</div>

---

## C9. 压水堆单栅元：3组模型对比

同一 $1.26$ cm 栅元、棒径 $0.82$ cm、$P_1$ 散射，比较方向求积、反射模型和扩散近似。

| 算例 | 模型 | $k_{\mathrm{eff}}$ | 读出的物理结论 |
|---|---|---:|---|
| `pincell_s8` | $S_8$，镜面反射 | **1.268728858** | 输运基准；伴随 $k^\dagger$ 与正向一致 |
| `pincell_s8_white` | $S_8$，白反射 | **1.268308611** | 比镜面低42.0 pcm，方向重新各向同性化 |
| `pincell_diffusion` | 多群扩散 | **1.280232905** | 比镜面 $S_8$ 高1150.4 pcm，未解析燃料自屏 |

<div class="warm">

强吸收燃料棒内热中子通量会明显凹陷。扩散近似把这种空间自屏抹平，因而可高估热中子利用与 $k_{\mathrm{eff}}$。这类问题应优先用输运模型。

</div>

---

## C10. 棒分辨微组件：1组计算

`lattice_s8` 在 $2\times2$ UO₂/MOX/毒物微组件上执行 $S_8$ + DSA 本征计算，并求3阶模态。

<div class="c55">
<div class="small">

- $k_{\mathrm{eff}}=\mathbf{0.697431595}$；
- $k^\dagger=0.697431593$，与正向一致到约 $10^{-9}$；
- 优势比 $DR=0.05095$，高阶模态衰减快；
- 热群通量图应能分辨毒物棒内深凹陷和水隙热峰；
- 粒子平衡 $4.65\times10^{-14}$。

**这组说明：** 组件计算不只看一个 $k$，还要看强材料非均匀处的局部通量形状和伴随对偶性。

</div>
<div>


![h:390 棒分辨微组件热群通量](../../validation/figures/neutron_lattice_sn.svg)


</div>
</div>

---

## C11. Dog-leg 空腔通道：4组计算

同一 L 形低截面通道，逐步提高方向分辨率，并与扩散模型比较四个位置的标量通量。

| 算例 | 方向模型 | 源区(1,1) | 直段(6,1) | 拐角(6,7) | 出口(9.5,7) |
|---|---|---:|---:|---:|---:|
| `dogleg_s4` | $S_4$，12方向 | 2.8611 | 0.4399 | 0.2886 | 0.2437 |
| `dogleg_s8` | $S_8$，40方向 | 2.9402 | 0.5593 | 0.2476 | 0.2059 |
| `dogleg_high_angle` | 积求积 $8\times32$，128方向 | **2.9499** | **0.6678** | **0.2323** | **0.1902** |
| `dogleg_diffusion` | 扩散，空腔 $D$ 很大 | 0.7351 | 0.3794 | 0.3774 | 0.3768 |


![h:265 Dog-leg出口输运与扩散对比](../../validation/figures/neutron_dogleg.svg)


<div class="tiny box">

方向增加后，自由飞行贯穿和拐角衰减逐渐清晰；扩散把通量过度抹平，源区低估、出口高估，说明在近似真空通道中扩散假设失效。

</div>

---

<!-- _class: divider -->
<!-- _paginate: false -->

# 12组中子—热—流耦合计算

## 先静态与单场，再逐步打开先驱核、浮力、功率反馈与瞬态

---

## C12. 耦合结果怎么读：三类证据（教材9.5）

| 证据类型 | 能说明什么 | 本组算例中的例子 |
|---|---|---|
| 与独立参考值比较 | 模型和实现的准确度 | Step 1.1—1.4 反应性变化；Step 0.2（有未解释偏差） |
| 守恒与解析不变量 | 离散与耦合**自洽**，不代表模型正确 | 平均盐温、CHT 热流、$Q_{cool}/P$ |
| 标定量、冒烟测试 | **不能**作为验证 | Step 2.1 功率振幅 |

![h:300 两个耦合算例的几何与边界条件](../figures/chap9/fig9-05-benchmark-geometry.svg)

---

## C13. 熔盐堆方腔：共同设置与解析温度计（教材9.5.1）

$2\times2$ m 顶盖驱动腔，四壁无滑移、绝热、中子真空；6群扩散 + 8组对流先驱核（$\beta=688.25$ pcm）；网格 $32^2$，检查 $48^2$。

- 熔盐 $\rho_0=2000$、$\mu=50$（$Re=40$）、$c_p=3075$、$k_{th}=0.5$、$\beta_T=2\times10^{-4}$；$U_{lid}=0.5$ m/s（自然对流取0）；
- 体冷源 $\gamma=10^6\ \mathrm{W/(m^3K)}$，$T_{sink}=900$ K；功率 0.2、0.6、1.0 GW。

四壁绝热，全域能量积分给出**与流态无关**的平均温度：
$$
\boxed{\overline T=900+\frac{P}{4\times10^6}\ \mathrm K}\quad\Rightarrow\quad 950,\ 1050,\ 1150\ \mathrm K
$$

<div class="warm small">

核数据取自 Tiberga 等（2020）附录 A，**不做标定**，静态反应性是计算结果；无多普勒项；先驱核对流用二阶中心格式。

</div>

<div class="box small">

阶段顺序：0.2 静态 → 1.1 只开先驱核迁移 → 1.2 固定流场加反馈 → 1.3 浮力流 → 1.4 全耦合功率扫描 → 2.1 瞬态。

</div>

---

## C14. 静态与先驱核漂移：Step 0.2、1.1

| 算例 | 打开的机制 | 结果 | 能否算验证 |
|---|---|---|---|
| `step02_static` | 900 K 等温、无流 | $k=1.004762$（$+473.91$ pcm；文献 $+411$—$+421$） | 部分：高约 55 pcm，原因未明 |
| `step11_dnp_drift` | 顶盖流 + 先驱核对流 | $k=1.004152$；$\Delta\rho=-60.47$ pcm（文献 $-62.1$） | 是：差 2.6%，门限 $\pm5$ pcm |

![h:310 先驱核随流造成的缓发源偏移](../../validation/figures/nth_msr_dnp_shift.svg)

<div class="warm small">

此前该项为 $-48.09$ pcm（低23%），三个原因叠加：旧代理数据（扩散系数偏大3—5.5倍，主因）、一阶迎风的数值扩散、静态与漂移工况缓发能谱不一致。现已改用文献数据、二阶中心格式和一致的静态参考。静态反应性比文献高约55 pcm，原因未明（边界离散？未验证）。

</div>

---

## C15. 温度反馈：Step 1.2、1.3

| 算例 | 流场 | $\Delta\rho$ | $\overline T$ / $T_{\max}$ | 能量误差（外迭代） |
|---|---|---:|---|---|
| `step12_thermal_fixedflow` | 固定顶盖流 | $-1197.8$ pcm（相对 Step 1.1：$-1137.4$） | 1150.000 / 1348.22 K | $2.2\times10^{-10}$（7） |
| `step13_natconv` | 纯自然对流，$\lvert\mathbf U\rvert_{\max}=0.211$ m/s | $-1194.3$ pcm | 1150.000 / 1315.33 K | $3.2\times10^{-10}$（7） |

![h:270 纯自然对流耦合云图](../../validation/figures/nth_msr_natconv_contour.svg)

<div class="box small">

平均温度精确落在解析值上，说明功率、热源、冷源守恒一致。反应性变化与文献比较：Step 1.2（相对 1.1）$-1137.4$ 对 $-1148$；Step 1.3 $-1194.3$ 对 $-1213.5$ pcm，低1%—2%，脚本门限5%。旧代理数据曾给出约3倍的偏差。

</div>

---

## C16. Step 1.4：功率扫描与网格，4组

| 算例 | 功率 / 网格 | $k_{\mathrm{eff}}$；$\Delta\rho$ | $\overline T$ / $T_{\max}$ |
|---|---|---|---|
| `step14_p02` | 0.2 GW；$32^2$ | 1.002052；$-269.2$ pcm（文献 $-276.0$） | 950 / 992.47 K |
| `step14_p06` | 0.6 GW；$32^2$ | 0.997581；$-716.4$ pcm（文献 $-728.7$） | 1050 / 1164.54 K |
| `step14_p10` | 1.0 GW；$32^2$ | 0.992985；$-1180.4$ pcm（文献 $-1197.8$） | 1150 / 1321.09 K |
| `step14_p10_fine` | 1.0 GW；$48^2$ | 0.992910；$-1188.0$ pcm | 1150 / 1324.76 K |

<div class="c55">
<div>

![h:270 功率反馈扫描](../../validation/figures/nth_msr_power_sweep.svg)

</div>
<div class="box small">

- 近似线性负反馈，按平均盐温约 $-4.6$ pcm/K；
- 满功率浮力与顶盖驱动同量级（$Ri\approx3.9$，$\lvert\mathbf U\rvert_{\max}=0.469$ m/s）；
- 两套网格反应性差 $7.6$ pcm（约占总反馈 0.6%）。

</div>
</div>

---

## C17. Step 2.1：冷却扰动瞬态，1组

$\gamma(t)=\gamma_0[1+0.1\sin(\pi t)]$（$\pm10\%$，0.5 Hz），$0\le t\le4$ s，$\Delta t=0.05$ s。

<div class="c55">
<div>

![h:370 冷却扰动下的功率与平均温度响应](../../validation/figures/nth_msr_transient.svg)

</div>
<div class="small">

- $P/P_0\in[0.9918,\ 1.0186]$；
- $\overline T\in[1147.98,\ 1151.25]$ K；
- 平均约 4 次隐式子迭代/步。

**链条：** 冷却增强 → 盐温下降 → 正反应性 → 功率上升，表现为滞后的负荷跟踪。

<div class="warm">

只算了一个频率，没有文献基准值；脚本只检查功率摆幅是否在合理区间。属于冒烟测试。

</div>

</div>
</div>

---

## C18. 压水堆半通道：二维平板代理模型（教材9.5.2）

<div class="c55">
<div class="small">

$x$ 横向、$H=2$ m 轴向的**平板**模型，不是圆柱燃料棒。

- **固体** $14\times36$：燃料 0—4.5 mm（$k=4$），包壳到 5.3 mm（$k=16$）；
- **冷却剂** $12\times44$：5.3—12.3 mm，$U_{in}=0.8$ m/s，$T_{in}=560$ K，$\dot mc_p=21772.8$ W/(m·K)；
- **中子** $22\times40$：两群扩散，左右反射、上下真空；
- 直接慢化剂释热 2.5%；
- 三套网格互不匹配。

<div class="warm">

冷却剂导热系数取 60 W/(m·K) 代替湍流混合；核数据和物性为简化值。

</div>

</div>
<div>

![h:430 三区域温度与功率分布](../../validation/figures/nth_pwr_contours.svg)

</div>
</div>

---

## C19. 压水堆：3组功率工况

| 算例 | 设置 | $k_{\mathrm{eff}}$；反馈 $\Delta\rho$ | $AO$ | $T_{f,\max}$ / $T_{out}$ | CHT 不平衡（外迭代） |
|---|---|---|---:|---|---|
| `pwr_uncoupled` | 750 kW/m，无反馈 | 1.333906（基线） | 0.0000 | 966.2 / 594.45 K | $4.7\times10^{-15}$（1） |
| `pwr_low_power` | 375 kW/m | 1.320208；$-777.8$ pcm | $-2.81\%$ | 754.7 / 577.22 K | $2.7\times10^{-15}$（7） |
| `pwr_nominal` | 750 kW/m | 1.307216；$-1530.7$ pcm | $-5.51\%$ | 944.1 / 594.45 K | $2.1\times10^{-15}$（8） |

<div class="columns">
<div>

![h:255 轴向功率分布](../../validation/figures/nth_pwr_axial_power.svg)

</div>
<div>

![h:255 轴向温度剖面](../../validation/figures/nth_pwr_axial_temps.svg)

</div>
</div>

<div class="box small">

上部水温高、密度低、慢化弱，功率峰移向下部冷端。$Q_{cool}/P=0.99999$ 与界面热流机器精度守恒证明**数据传递正确**；$k_{\mathrm{eff}}$、$AO$、温度绝对值没有外部参考解。

</div>

---

## C20. 40组覆盖核对与复现

| 层次 | 算例 | 数量 |
|---|---|---:|
| 纯吸收、临界、扩散与边界 | 衰减5 + 临界1 + 扩散/边界5 | 11 |
| 模态、加速、堆芯基准、动力学 | modes2 + Reed2 + IAEA3 + TWIGL2 | 9 |
| 栅元、组件与屏蔽 | pincell3 + lattice1 + dogleg4 | 8 |
| MSFR 分阶段耦合 | Steps 0.2/1.1/1.2/1.3 + 1.4 四组 + 2.1 | 9 |
| PWR 半通道 | 无反馈、半功率、额定功率 | 3 |
| **总计** | **28 + 12** | **40** |

```bash
make -j
make validate-neutron    # 28组中子学
make validate-nth        # 9组 MSFR + 3组 PWR
```

<div class="box small">

指标表：`validation/neutron_metrics.csv`、`validation/nth_metrics.csv`。教材：`textbook/Chap6-neutron.md`、`textbook/Chap9-neutron-heat-flow.md`。先看 $k$ 与收支，再看收敛历史，最后看局部场。

</div>
