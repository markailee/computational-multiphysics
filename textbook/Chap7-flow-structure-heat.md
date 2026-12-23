# 第7章 多物理场耦合：流—固—热耦合与结构热应力

多物理场耦合的基本问题是：**每个子域满足自己的控制方程，同时在同一时间层满足界面运动学、界面动力学和整体守恒。** 第7—9章分别讨论流—固—热、声—流—固和中子—热—流耦合。本章先给出统一概念、算例索引和复现入口，再讨论流—固—热耦合与结构热应力。

## 7.1 耦合内容导航

| 章节 | 主要物理链 | 核心内容 | 代表问题 |
|---|---|---|---|
| [第7章 流—固—热耦合](Chap7-flow-structure-heat.md) | 流动换热 $\leftrightarrow$ 固体导热 $\to$ 热弹性变形 $\to$ 流道变化 | 共轭传热、调和热导、热应变、双域协同变形、FTSI | 匹配/非匹配通道、加热圆柱、热弹性通道与加热翅片 |
| [第8章 声—流—固耦合](Chap8-acoustic-flow-structure.md) | 背景流 $\to$ 声传播；流体/声压 $\leftrightarrow$ 结构运动 | 流声分解、声学人工边界、ALE-GCL、虚功映射、固声双向耦合 | 剪切流折射、弹性通道、悬臂折板、柱—腔与板—腔 |
| [第9章 中子—热—流耦合](Chap9-neutron-heat-flow.md) | 裂变功率 $\to$ 温度/流动 $\to$ 密度与截面 $\to$ 裂变功率 | 截面反馈、对流先驱核、守恒体映射、MSR/PWR 稳态与瞬态耦合 | CNRS 2D MSFR 与二维 PWR 单通道 |

第7—9章均包含控制方程、界面条件、离散方法、求解流程、定量算例、结果图、守恒检查和习题。节号按各章文件名编排。第7章和第9章的公式号、结果图号保留原第6章编号；第8章已改为按章编号（8.x），验证报告中引用的式（6.51a）对应现在的式（8.43）。算例名称保持不变。

## 7.2 统一耦合观点

把流体、结构、声学、热场和中子场的离散未知量统一记为 $\mathbf x_m$。整体问题可写为

$$
\mathbf R_m(\mathbf x_m,\mathbf x_{\setminus m})=\mathbf 0,
\qquad m\in\{f,s,a,T,n\}.
\tag{6.1}
$$

分区求解并不意味着简单地“依次运行一次”。如果存在双向反馈，就必须在同一稳态迭代或同一时间步内反复交换数据，直到耦合残差满足要求。

| 耦合界面或重叠区域 | 正向传递 | 反向传递 | 必须保持的条件 |
|---|---|---|---|
| 流 $\to$ 声 | $\mathbf U,P,T,\rho_0,c$ 与流致声源 | 弱可压分解中通常忽略 | 背景场时间层一致、亚声速对流算子一致 |
| 流 $\leftrightarrow$ 固 | 压力和黏性总面力 | 界面位移、速度和加速度 | 总力、总力矩、虚功、无滑移与 GCL |
| 固 $\leftrightarrow$ 声 | 法向加速度 | 声压扰动面力 | 力—加速度映射共轭、界面功率一致 |
| 流 $\leftrightarrow$ 固热 | 流体侧温度与传热导纳 | 固体侧温度与热流 | 温度/接触热阻关系、重叠段热流守恒 |
| 固热 $\to$ 结构 | 单元温度到节点温度 | 结构变形可同时更新两套网格 | 自由热膨胀无虚假应力、界面几何一致 |
| 中子 $\leftrightarrow$ 热流 | 裂变体积热源 | 温度、密度和流速 | 总功率、粒子平衡、截面反馈时间层一致 |

### 7.2.1 单向与双向

- **单向耦合**只保留一个作用方向，例如由已收敛流场生成 Curle 声源并计算远场声压。它适用于反馈足够小或有明确模型分解依据的问题。
- **双向松耦合**每个时间步只交换一次或少数几次数据，成本较低，但可能产生时间滞后、界面能量误差和强耦合失稳。
- **双向紧耦合**在同一时间步内进行 Picard 或 quasi-Newton 子迭代，直到界面残差收敛。
- **整体耦合**把所有未知量放入统一非线性系统；“整体”描述代数组织方式，与“紧耦合”的时间一致性概念不同。

### 7.2.2 界面与体积映射

不同物理场可以使用不同网格和变量位置：流体与固热通常采用单元中心有限体积法，结构和声学采用节点中位对偶控制体，中子学又可能使用独立的均匀化网格。因此需要三类映射：

1. **界面重叠段映射**：用于非匹配流固力/位移、固声压力/加速度和流固热温度/热流。
2. **共域单元—节点映射**：用于固体温度到结构节点温度，保证热载荷与结构离散一致。
3. **重叠体守恒映射**：用于流场背景量到声学网格，以及中子功率和热工温度在非匹配网格间传递。

力和运动的映射应满足虚功共轭；热源和温度的体积映射应分别保持总功率和正确的体平均；热流映射必须在每个重叠段上平衡。

## 7.3 统一求解流程

```text
初始化各区域网格、物理场和历史变量
进入稳态外迭代或瞬态时间步 [tn, tn+1]
    保存需要回滚的 tn 状态
    开始耦合子迭代 k
        用最新耦合估计更新材料、截面、背景场和映射几何
        从相同的 tn 状态回滚并推进各子域求解器
        在界面或重叠体上执行守恒数据传递
        对强耦合量进行固定松弛或 Aitken 动态松弛
        检查子域残差、界面残差和全局守恒
    直到联合收敛
    接受新状态并输出诊断量
```

Aitken 更新写为

$$
\mathbf d^{(k+1)}=\mathbf d^{(k)}+\omega_k\mathbf r^{(k)},
\qquad
\omega_k=-\omega_{k-1}
\frac{(\mathbf r^{(k-1)})^{\mathrm T}(\mathbf r^{(k)}-\mathbf r^{(k-1)})}
{\|\mathbf r^{(k)}-\mathbf r^{(k-1)}\|_2^2},
\tag{6.55–6.57}
$$

实际实现还需限制松弛因子、处理小分母，并在瞬态子迭代中保证所有求解器从同一个 $t_n$ 状态重新推进。

## 7.4 验证算例总索引

三套自动化测试共包含 **30 项**耦合及配套固体导热验证：`make validate-coupling` 7 项、`make validate-coupling-complex` 11 项、`make validate-nth` 12 项。下表所示算例的完整几何、网格、边界条件和结果讨论位于对应章节。

| 类别 | 验证算例 | 关键结果 | 详细位置 |
|---|---|---|---|
| 流—声与非均匀介质声学（4） | `uniform_convected_wave`、`poiseuille_shear_refraction`、`complex_aeroacoustic_thermal_refraction`、`complex_acoustic_oblique_absorbing` | 对流行波 $L_2=1.044\%$；剪切聚焦 $1.874\times$；热声聚焦 $2.48\times$；斜流多普勒比差 $1.10\%$ | [第8章](Chap8-acoustic-flow-structure.md)，§8.7.2，图8.8—8.10 |
| ALE 与流固耦合（4） | `complex_ale_gcl_freestream`、`ale_channel_fsi`、`complex_fsi_cavity_transient_ale`、`complex_fsi_baffle_bending` | GCL 误差约 $10^{-14}$；通道最大位移 $11.06$ mm；弹性底腔面积守恒、峰值 $0.415$ mm；折板端部 $76.41$ mm | [第8章](Chap8-acoustic-flow-structure.md)，§8.7.4，图8.15—8.19 |
| 共轭传热与 FTSI（5） | `cht_matching_exact`、`cht_nonmatching_convection`、`complex_cht_heated_cylinder`、`heated_channel_thermoelastic_ftsi`、`complex_ftsi_heated_fin` | 非匹配 CHT 不平衡 $2.24\times10^{-15}$；热弹性出口抬升 $29.62$ mm；双域几何缝隙 $5.0\times10^{-13}$ m | [第7章](Chap7-flow-structure-heat.md)，§7.9.4，图6.9—6.14 |
| 固—声双向耦合（2） | `coupled_bar_cavity_vibroacoustics`、`complex_vibro_2d_plate_cavity` | 耦合基频差 $0.606\%$；板—腔 $89.2\%$ 能量交换下总漂移 $0.007\%$ | [第8章](Chap8-acoustic-flow-structure.md)，§8.7.3，图8.11—8.14 |
| 核—热—流（12） | CNRS 2D MSFR Steps 0.2—2.1（9 项）；2D PWR 通道（3 项） | 先驱核漂移 $-48.09$ pcm；PWR 额定工况 $AO=-5.51\%$；CHT 不平衡 $2.07\times10^{-15}$ | [第9章](Chap9-neutron-heat-flow.md)，§9.5，图9.7—9.15 |
| 固体导热基础算子（3） | `solid_heat_composite_jump`、`solid_heat_transient_bdf2`、`solid_heat_robin_source` | 10:1 导热跃变、BDF2 时间精度和隐式 Robin + 体热源验证 | [第2章](Chap2-finite-volume-method.md)，§2.5.2、2.7.2、2.9.3 与 2.12.5 |

## 7.5 统一的验收清单

- **单场先收敛**：每个子域在耦合前已通过自身的解析解、守恒和网格/时间步测试。
- **界面再收敛**：位移、速度、加速度、温度、力、热流或体积源在相同时间层达到一致。
- **积分量要守恒**：检查总力、总力矩、界面功、总功率、总换热量和粒子平衡。
- **运动网格不产生源**：自由流保持、GCL、正体积和网格质量必须同时满足。
- **结果要有收敛证据**：至少比较两组网格或时间步；复杂算例还需与解析解、理论参考或文献基准比较。
- **后处理量要有物理定义**：声能使用压力与质点振速计算，热能和机械功分别检查，反应性统一用 pcm 表示。

## 7.6 复现命令与配套讲义

```bash
make -j

# 流—声、流—固、CHT、固—声与 FTSI 标准算例
make validate-coupling

# 大变形、曲线界面、二维板—腔和热声折射等复杂算例
make validate-coupling-complex

# CNRS MSFR 与 PWR 核—热—流耦合算例
make validate-nth
```

- [结构力学与流—固—热耦合：直观解释、完整推导与算例（第4、7章讲义）](ppt/structure-elasticity-coupling.md)
- [声学输运与全部声学/耦合声学算例（简明讲义）](ppt/acoustic-transport-coupling.md)
- [中子输运与全部中子/耦合中子算例（简明讲义）](ppt/neutron-transport-coupling.md)
- [标准耦合验证报告](../validation/coupling_validation.md)
- [复杂耦合验证报告](../validation/coupling_complex_validation.md)
- [核—热—流验证报告](../validation/nth_validation.md)

---

本章把流固耦合扩展到温度场：**流体与固体先通过共轭传热确定界面温度和热流，固体温度再产生热应变与热应力，结构变形最后反馈到流体网格和固体导热网格。** 三条路径必须同时收敛，单独收敛某一个温度场或位移场还不够。

![流—热—固耦合路径与守恒检查示意图](figures/chap6-2-flow-structure-heat-sketch.svg)

**导读图6.2-A** 流—热—固三场耦合。流体与固热区域交换温度和热流，固热区域向结构提供节点温度，流体向结构提供机械面力，结构位移同时驱动两套热工网格变形。

## 本章学习路线

1. 先理解流固界面的运动学、动力学、非匹配虚功映射与 ALE 几何守恒。
2. 再由流体和固体能量方程建立温度连续、热流守恒的共轭传热界面。
3. 用串联热阻理解调和热导消元为何能跨越很大的材料导热系数比。
4. 把热应变引入结构本构和对偶面载荷，区分自由热膨胀与受约束热应力。
5. 通过匹配/非匹配 CHT、曲线加热圆柱、热弹性通道与加热柔性翅片完成验证。

## 7.7 耦合系统的统一描述

### 7.7.1 主要耦合路径

流—固—声系统包含以下主要作用路径。

- **流动与结构**：流体向结构施加压力和黏性面力，结构向流体提供界面位移和速度。
- **流动与声场**：背景流动决定声波对流、折射和部分声源项，声学扰动在弱可压分解中通常不显著反作用于平均流动。
- **结构与声场**：声压向结构施加扰动载荷，结构法向加速度向声场提供振动边界。
- **热效应**：流固界面交换温度和热流，结构温度产生热应变，流体温度反过来影响密度、黏度和声速。

并非所有问题都需要同时保留全部路径。刚性结构的流致噪声可省略结构变形；小振幅振动与静止介质可只解结构声耦合；温差很小且热膨胀可忽略时，可在流固耦合中省略热方程。模型简化的依据应是耦合强度和时间尺度，而不是求解器是否提供了相应模块。

### 7.7.2 子域方程与界面残差

将流体、结构、声学和热场的离散未知量分别记为 $\mathbf x_f$、$\mathbf x_s$、$\mathbf x_a$ 和 $\mathbf x_T$。整体系统可抽象为

$$
\mathbf R_m(\mathbf x_m,\mathbf x_{\setminus m})=\mathbf 0,
\qquad m\in\{f,s,a,T\},
\tag{6.1}
$$

其中 $\mathbf x_{\setminus m}$ 表示对子域 $m$ 有输入的其他场。分区法依次求解各个 $\mathbf R_m$，通过外迭代使界面条件收敛；整体法则把所有残差和未知量放入同一个非线性系统。

界面条件通常包括：

1. **运动学连续**：位移、速度或法向加速度相容；
2. **动力学平衡**：面力或热流满足作用与反作用；
3. **几何守恒**：运动网格体积变化与网格通量一致；
4. **功率一致**：非匹配网格映射不凭空产生或耗散界面功。

以结构外法线 $\mathbf n_s$ 指向声学域为例，小振幅结构声耦合中的界面功率可写为

$$
\mathcal P_{a\leftarrow s}
=\int_\Gamma p'\,\dot{\mathbf u}_s\cdot\mathbf n_s\,\mathrm d\Gamma.
\tag{6.2}
$$

结构从声场获得的功率应为 $-\mathcal P_{a\leftarrow s}$。离散压力映射和加速度映射若不能保持这一共轭关系，即使总力误差很小，也可能在长期计算中产生虚假能量。

### 7.7.3 单向、双向和整体耦合

单向耦合只保留一个作用方向，例如先把流场压力传递给结构，而不把结构变形反馈给流场。它适合反馈影响很小的问题，但不能通过增加外迭代“变成”双向耦合。

双向分区耦合分为：

- **松耦合或显式分区**：每个时间步只交换一次或少数几次数据，不在当前时间层消除全部界面残差；
- **紧耦合或隐式分区**：每个时间步内反复求解子域并交换数据，直至界面残差满足容差；
- **整体耦合**：所有变量在同一个矩阵或统一非线性框架中同步更新。

“紧耦合”描述时间层内的一致性，“整体耦合”描述代数系统组织方式，两者不是同义词。紧耦合分区法同样需要求解大量代数子系统，只是没有显式构造整体矩阵。

### 7.7.4 多区域异构求解器划分与离散数据匹配

在工程多物理场仿真中，不同物理区域往往各自采用最适合该控制方程的网格与离散格式，因而天然形成**多区域异构求解器耦合（Multi-Region Heterogeneous Solver Coupling）**架构。本课程软件框架把计算域分解为若干物理区域（Region），每个区域拥有独立的非结构网格、物性参数、边界条件与专用求解器，区域之间通过显式定义的耦合界面（Interface）或重叠体映射（Volume Transfer）交换守恒量：

| 物理区域 | 控制方程 | 空间离散格式 | 主未知量存储位置 | 对应求解器模块 |
|---|---|---|---|---|
| 流体区域 $\Omega_f$ | Navier–Stokes + 流体能量方程 | 单元中心有限体积法（SIMPLE + EnergyModel） | 速度 $\mathbf U$、压力 $P$、温度 $T_f$ 存于单元中心；通量存于边界面 | `SimpleSolver` + `EnergyModel` |
| 固体导热区域 $\Omega_{T,s}$ | 固体瞬态/稳态热传导方程 | 单元中心有限体积法 | 固体温度 $T_s$ 存于单元中心；热流存于边界面 | `SolidHeatSolver` |
| 结构力学区域 $\Omega_s$ | 线弹性/热弹性静力与动力方程 | 节点中心中位对偶控制体有限体积法 | 位移 $\mathbf u_s$、速度 $\dot{\mathbf u}_s$、加速度 $\ddot{\mathbf u}_s$ 存于节点；应力存于单元与对偶面 | `ElasticSolver` |
| 声学区域 $\Omega_a$ | 含平均流对流声学波动方程 | 节点中心中位对偶控制体有限体积法 | 声压扰动 $p'$、$\dot p'$、$\ddot p'$ 存于节点；背景 $(\rho_0,c_0,\mathbf M)$ 存于原始单元 | `AcousticSolver` |

这种多区域异构设计的核心技术难点在于**跨越不同变量存储位置的守恒映射与稳定性控制**：

1. **流—热耦合（CHT：单元中心 $\leftrightarrow$ 单元中心）**：流体边界面与固体边界面（支持匹配与非匹配网格）之间交换界面温度与法向热流，必须克服任意导热系数比 $k_s/k_f$ 引起的迭代发散。
2. **流—固耦合（FSI：单元中心 $\leftrightarrow$ 节点中心对偶 FVM）**：流体作用于结构的总面力 $\mathbf t_{f\to s}=\boldsymbol\sigma_f\mathbf n_s=(P\mathbf I-\boldsymbol\tau)\mathbf n_f$ 必须按总力守恒（两侧界面几何重合时虚功亦守恒）投影到结构节点控制体上；结构节点位移与速度反向插值回流体边界面，驱动 ALE 动网格光顺与无滑移壁面速度条件。
3. **流—声耦合（Aeroacoustics：单元中心 $\to$ 节点中心对偶 FVM）**：流体区域的背景速度、密度和声速按体积/最近单元插值到声学区域的原始单元中以重构对流张量 $\mathsf A=\mathsf I-\mathbf M\otimes\mathbf M$ 与混合矩阵 $\mathsf C^{\mathrm{conv}}$；同时以流体压力的二阶时间导数 $-\frac1{\rho_0c_0^2}\frac{\partial^2 P}{\partial t^2}$ 或固壁脉动载荷的 Curle 偶极子作为声源驱动声场（见第8章8.3节）。
4. **固—声耦合（Vibroacoustics：节点中心对偶 FVM $\leftrightarrow$ 节点中心对偶 FVM）**：声学界面声压 $p'$ 转化为结构面力载荷 $-p'\mathbf n_s$，结构界面法向加速度 $\ddot{\mathbf u}_s\cdot\mathbf n_s$ 转化为声学 Neumann 通量边界 $\partial p'/\partial n_a=\rho_0\ddot{\mathbf u}_s\cdot\mathbf n_s$，两者必须在同一时间层通过隐式分区迭代收敛以消除附加质量/附加刚度失稳。
5. **流—热—固耦合（FTSI：三场多区域耦合）**：流体 $\Omega_f$ 与固体导热 $\Omega_{T,s}$ 通过共轭传热耦合得到界面及体温度场 $T_s$，再将 $T_s$ 从单元中心插值到结构节点计算对偶面热应力载荷 $\mathbf F_{\mathrm{th}}$，并与流体机械面力 $\mathbf F_f$ 叠加驱动结构变形 $\mathbf u_s$，进而反馈给流体域边界与网格。

上述五类耦合共享同一套多区域耦合协调器架构（见第7.10.5节），通过统一的区域配置、几何映射器（`InterfaceMapper`）、状态保存/回滚机制以及 Aitken 动态松弛器实现稳态与瞬态求解。每个 `coupling_type` 对应一种固定的耦合组合，不能任意拼接（见第8章8.6节）。

## 7.8 流固耦合与 ALE 动网格

### 7.8.1 ALE 流体方程

在任意 Lagrange–Euler（ALE）框架中，网格以速度 $\mathbf U_g$ 运动。积分形式的连续性方程为

$$
\frac{\mathrm d}{\mathrm dt}\int_{V(t)}\rho\,\mathrm dV
+\int_{\partial V(t)}\rho(\mathbf U-\mathbf U_g)\cdot\mathbf n\,\mathrm dS=0.
\tag{6.29}
$$

动量方程为

$$
\begin{aligned}
&\frac{\mathrm d}{\mathrm dt}\int_{V(t)}\rho\mathbf U\,\mathrm dV
+\int_{\partial V(t)}\rho\mathbf U(\mathbf U-\mathbf U_g)\cdot\mathbf n\,\mathrm dS\\
&\quad=\int_{\partial V(t)}(-p\mathbf I+\boldsymbol\tau)\mathbf n\,\mathrm dS
+\int_{V(t)}\rho\mathbf b\,\mathrm dV.
\end{aligned}
\tag{6.30}
$$

网格速度只改变相对对流通量，不应被误加到物理速度边界条件中。控制体体积随时间变化，时间项中的 $V_P^{n+1}$ 和 $V_P^n$ 也必须保留。

### 7.8.2 几何守恒定律

均匀流在任意网格运动下应保持不变，这要求离散几何守恒定律（GCL）成立：

$$
\frac{V_P^{n+1}-V_P^n}{\Delta t}
=\sum_{f\in\mathcal F_P}\frac{\delta V_f^{n+1}}{\Delta t}.
\tag{6.31}
$$

其中 $\delta V_f^{n+1}$ 是面 $f$ 在一个时间步内扫过的体积。网格通量必须由扫过体积得到，而不是用某个任意时刻的网格速度乘面积；二维扫过面积的算式和 BDF2 对应的通量见第8章式（8.49）、（8.50）。若网格位移更新与时间积分不同步，即使结构位移很小，也可能产生虚假质量源和压力振荡。自由流保持试验是动网格程序的必要检查。

### 7.8.3 结构方程与流固界面条件

结构离散方程沿用第4章的形式：

$$
\mathbf M_s\ddot{\mathbf d}
+\mathbf C_s\dot{\mathbf d}
+\mathbf K_s\mathbf d
=\mathbf F_s^{\mathrm{other}}+\mathbf F_{f\rightarrow s}.
\tag{6.32}
$$

非线性结构应把 $\mathbf K_s\mathbf d$ 替换为内力矢量 $\mathbf f_{\mathrm{int}}(\mathbf d)$。

无滑移流固界面满足位移和速度连续：

$$
\mathbf x_g=\mathbf x_{g,0}+\mathbf d_\Gamma,
\qquad
\mathbf U_f=\dot{\mathbf d}_\Gamma
\qquad \text{在 }\Gamma_{fs}\text{ 上}.
\tag{6.33}
$$

无滑移条件还包括切向速度；无黏或滑移模型通常只约束法向运动。动力学条件要求两侧面力作用与反作用。令 $\mathbf n_f$ 和 $\mathbf n_s$ 分别为流体和结构外法线，则 $\mathbf n_s=-\mathbf n_f$，且

$$
\boldsymbol\sigma_f\mathbf n_f
+\boldsymbol\sigma_s\mathbf n_s=\mathbf 0,
\qquad
\boldsymbol\sigma_f=-p\mathbf I+\boldsymbol\tau.
\tag{6.34}
$$

结构载荷由流体总 Cauchy 应力积分得到，不能只保留压力而遗漏重要黏性面力。若流声分解同时存在，则总法向压力应由 $P+p'$ 组成，但平均预载和声学扰动载荷不能重复计算。

**封闭流体域的不可压缩约束与压力水平。** 若不可压流体域的所有边界都给定速度（顶盖方腔、充液容器等，没有任何固定压力边界），对 $\nabla\cdot\mathbf U=0$ 在整个域上积分可得流体面积不能改变：

$$
\oint_{\partial\Omega_f}\mathbf U\cdot\mathbf n_f\,\mathrm dS=0
\quad\Longrightarrow\quad
|\Omega_f(\mathbf d)|=|\Omega_f(\mathbf 0)|.
\tag{6.34a}
$$

同时，流场方程只能把压力确定到一个任意常数。SIMPLE 通常固定某个参考单元的压力修正值，得到相对压力 $\hat P$；真实压力是 $P=\hat P+p_0$，其中**压力水平 $p_0$ 由结构决定**：它是使式（6.34a）成立的拉格朗日乘子。记当前流体网格对应的界面位移为 $\mathbf d^{(k)}$，结构每次求解变为

$$
\mathbf K_{\mathrm{eff}}\mathbf d
=\mathbf F_{\mathrm{eff}}(\hat P,\boldsymbol\tau)+p_0\,\mathbf g_0,
\qquad
\mathbf g^{\mathrm T}\bigl(\mathbf d-\mathbf d^{(k)}\bigr)
=|\Omega_f(\mathbf 0)|-|\Omega_f(\mathbf d^{(k)})|.
\tag{6.34b}
$$

其中 $\mathbf K_{\mathrm{eff}}$ 是静力刚度或 Newmark 有效矩阵；$\mathbf g_0$ 是单位压力按界面载荷映射（第7.8.4节）得到的结构节点力；$\mathbf g=\mathbf H_{f\leftarrow s}^{\mathrm T}\mathbf g_f$ 是流体面积对结构节点位移的导数，$\mathbf g_{f,a}=\sum_{f\ni a}\tfrac12A_f\mathbf n_f$。约束只有一个标量，用两次线性求解即可消去：

$$
\mathbf K_{\mathrm{eff}}\hat{\mathbf d}=\mathbf F_{\mathrm{eff}},
\quad
\mathbf K_{\mathrm{eff}}\mathbf z=\mathbf g_0,
\quad
p_0=\frac{\mathbf g^{\mathrm T}(\mathbf d^{(k)}-\hat{\mathbf d})+|\Omega_f(\mathbf 0)|-|\Omega_f(\mathbf d^{(k)})|}{\mathbf g^{\mathrm T}\mathbf z},
\quad
\mathbf d=\hat{\mathbf d}+p_0\mathbf z.
\tag{6.34c}
$$

动力计算中速度和加速度必须由约束后的 $\mathbf d$ 按 Newmark 公式更新。耦合收敛时 $\mathbf d=\mathbf d^{(k)}$，约束的右端归零，多边形面积精确守恒。如果忽略这一约束，参考单元的连续性方程不被满足，它就成为一个隐性质量源：结构整体鼓出或凹陷，而各项耦合残差依然收敛，仅看残差无法发现。这是分区算法处理纯 Dirichlet 流体域时的“不可压缩困境”（Küttler、Förster 和 Wall，2006）。有固定压力出口的开放域不需要该约束。实现见 `ClosedVolumeConstraint`（`CouplingSchemes.hpp`）与 `ElasticSolver::setVolumeConstraint()`，稳态、瞬态 FSI 和 FTSI 共用。

### 7.8.4 非匹配网格与异构离散上的守恒数据传递

非匹配流固网格以及**单元中心流场—节点中心对偶结构场**之间需要严格守恒的空间映射。设流体侧界面由边界边集合 $\{f_j\}$ 组成（中心 $\mathbf x_{f,j}$、长度 $A_{f,j}$、流体外法向 $\mathbf n_{f,j}$），结构侧界面由边界边集合 $\{e_i\}$ 组成（两端点 $a_{i,0},a_{i,1}$、长度 $A_{s,i}$、结构外法向 $\mathbf n_{s,i}=-\mathbf n_{f}$）。

**1. 局部法向对齐的重叠段守恒面力映射（Face-to-Face $\to$ Dual Node）。** 对二维一般曲线、封闭环路（如圆柱绕流）或双面折板（如流道内悬臂薄板）界面，逐条目标结构边 $e_i=(a_{i,0},a_{i,1})$ 构造局部切向单位矢量 $\hat{\mathbf t}_i=(\mathbf x_{a_{i,1}}-\mathbf x_{a_{i,0}})/A_{s,i}$，仅筛选满足法向对置条件（$\mathbf n_{f,j}\cdot\mathbf n_{s,i}<0$，从而精确区分薄板迎风面与背风面）且法向间距小于几何容差的流体边 $f_j$，将其端点投影到 $e_i$ 的局部参数坐标 $\xi\in[0,1]$ 上，求得精确重叠区间 $[\xi_{ij}^-,\xi_{ij}^+]\subseteq[0,1]$ 及重叠长度与中点坐标：

$$
L_{ij}=A_{s,i}\max(0,\ \xi_{ij}^+-\xi_{ij}^-),
\qquad
\xi_{ij}=\frac12(\xi_{ij}^-+\xi_{ij}^+),
\qquad
\tilde L_{ij}=A_{f,j}\frac{L_{ij}}{\sum_{i'}L_{i'j}},
\qquad
\sum_i\tilde L_{ij}=A_{f,j}.
\tag{6.35a}
$$

流体作用于结构表面的总面力为 $\mathbf t_{f\to s,j}=-\boldsymbol\sigma_{f,j}\mathbf n_{f,j}=(P_j\mathbf I-\boldsymbol\tau_j)\mathbf n_{f,j}$（结构侧等效平均面力可表示为 $\mathbf t_{s,i}=\frac{1}{A_{s,i}}\sum_j\tilde L_{ij}\mathbf t_{f\to s,j}$）。曲线界面上投影长度之和未必恰好等于 $A_{f,j}$，因此式（6.35a）按流体边做了归一化。在每条重叠子段上以目标结构边的线性形函数 $N_0(\xi)=1-\xi$、$N_1(\xi)=\xi$ 进行积分分配，节点 $a$ 获得的耦合节点力为

$$
\mathbf F_{s,a}=\sum_{e_i\ni a}\sum_j \tilde L_{ij}\,h\,N_a(\xi_{ij})\,\mathbf t_{f\to s,j},
\tag{6.35b}
$$

其中 $h$ 为二维平面厚度。因为对任意子段恒有 $N_0(\xi_{ij})+N_1(\xi_{ij})=1$，下面第一式即**总力守恒**在任意非匹配网格上精确成立。当两侧界面几何重合（直线或共同折线）时，式（6.35b）是面力对结构形函数的精确积分，后两式（总力矩与虚功）也精确成立；两条曲线界面用不同折线逼近时，后两式只是近似成立：

$$
\sum_a\mathbf F_{s,a}
=\sum_j A_{f,j}h\,\mathbf t_{f\to s,j}
=\int_\Gamma\mathbf t_{f\to s}\,\mathrm d\Gamma,
\qquad
\sum_a(\mathbf x_a\times\mathbf F_{s,a})
=\int_\Gamma\mathbf x\times\mathbf t_{f\to s}\,\mathrm d\Gamma,
\qquad
\sum_a\mathbf d_a\cdot\mathbf F_{s,a}
=\int_\Gamma\mathbf d(\mathbf x)\cdot\mathbf t_{f\to s}\,\mathrm d\Gamma.
\tag{6.35c}
$$

（在匹配网格上 $\tilde L_{ij}=A_{s,i}$、$\xi_{ij}=1/2$，式（6.35b）自动退化为半边长法则 $\mathbf F_{s,a}=\sum_{e_i\ni a}\frac12 A_{s,i}h\,\mathbf t_{s,i}$。）

**2. 节点到面心的运动学插值（Dual Node $\to$ Face）。** 将流体界面节点或面心 $\mathbf x_{f,j}$ 投影到法向匹配的最近结构边界边 $e_i=(a_{i,0},a_{i,1})$，记局部参数坐标 $\xi\in[0,1]$，则流体侧界面位移、速度和加速度线性插值为

$$
\mathbf d_{f,j}=(1-\xi)\mathbf d_{a_{i,0}}+\xi\mathbf d_{a_{i,1}},
\qquad
\dot{\mathbf d}_{f,j}=(1-\xi)\dot{\mathbf d}_{a_{i,0}}+\xi\dot{\mathbf d}_{a_{i,1}},
\qquad
\ddot{\mathbf d}_{f,j}=(1-\xi)\ddot{\mathbf d}_{a_{i,0}}+\xi\ddot{\mathbf d}_{a_{i,1}}.
\tag{6.35d}
$$

若位移映射矩阵记为 $\mathbf H_{f\leftarrow s}$，理想的虚功共轭关系是 $\mathbf F_s=\mathbf H_{f\leftarrow s}^{\mathrm T}\mathbf F_f$。当每条流体边完整落在某一条结构边内（匹配或嵌套网格）时，式（6.35b）与式（6.35d）满足该关系；流体边跨过结构节点时，面心插值与该边上的平均值有 $O(h^2)$ 的差别。本项目中载荷映射由 `InterfaceMapper::mapTractionToTargetNodes()` 实现，运动插值由 `mapNodesToTargetPatchNodes()` 与 `mapNodesToTargetPatchFaces()` 实现。

**3. 体心到节点/体心的区域场插值（Volume Transfer）。** 对于共域或重叠区域耦合（例如固体导热单元中心温度 $T_s$ 传给同区域结构力学节点，或流场单元中心 $(\mathbf U,P,\rho,c)$ 传给声学单元），可采用：
- **共网格体心到节点**：面积/反距离加权平均 $T_a=\frac{\sum_{e\in\mathcal E_a}w_{a,e}T_e}{\sum_{e\in\mathcal E_a}w_{a,e}}$，并在边界节点融合界面边界值 $T_f$ 以消除外推误差；
- **异网格体心到体心**：基于最近邻或反距离加权（IDW）将源区域单元场平滑映射到目标区域单元中心。

对于大滑动、接触或浸没边界，不能始终假设节点一一对应，需要采用投影、切割面元或重叠网格守恒插值，并处理投影失败、空隙和穿透。

### 7.8.5 动网格方法

| 方法 | 基本处理 | 优点 | 主要限制 |
|---|---|---|---|
| 弹簧类比 | 网格边视为弹簧，解节点力平衡 | 实现简单、速度快 | 大变形易畸变，弹簧刚度影响大 |
| 扩散光顺 | 求解位移扩散方程 | 稳健、可控制边界层 | 极大变形仍可能失败 |
| 网格重构 | 删除畸变网格并重新生成 | 可处理较大变形 | 成本高，场插值引入误差 |
| 层铺法 | 增减或压缩边界层网格 | 法向活塞运动效率高 | 适用运动形式有限 |
| 浸没边界 | 固定背景网格，用边界力或切割单元表示结构 | 适合大位移 | 近壁精度与守恒处理复杂 |
| 重叠网格 | 多套网格独立运动并插值 | 适合多体相对运动 | 洞映射、插值和守恒实现复杂 |

弹簧类比可组装为 $\mathbf K_g\Delta\mathbf X=\mathbf B_g$；扩散光顺则常求解 $\nabla\cdot(D_g\nabla\mathbf X_g)=0$ 并施加界面位移。近壁网格可增大 $D_g$ 或弹簧刚度，以尽量保持边界层厚度和单元正交性。每次更新后必须检查负体积、扭曲和 GCL，不能只检查界面位置。

### 7.8.6 ALE 几何守恒与流固耦合算例描述与结果分析

为了逐层验证动网格离散几何守恒律（GCL）、非匹配界面守恒面力映射、拉普拉斯动网格光顺（含壁面切向滑移）以及 Aitken 动态松弛加速算法，本节汇总并剖析 `validate-coupling` 与 `validate-coupling-complex` 中的 4 个核心 ALE/FSI 基准算例。

#### 1. 算例配置与物理难点描述

1. **大振幅内部畸变动网格 GCL 自由流保持（`complex_ale_gcl_freestream`）**：
   - 在 $[0,1]^2\ \mathrm{m}^2$（$16\times16$ 网格，$\rho=1.0,\ \mu=0.02\ \mathrm{Pa\cdot s}$）上施加均匀斜向自由来流 $\mathbf U_\infty=(1.5,\,0.5)\ \mathrm{m/s}$、$P_\infty=0$（左/下边界固定速度，右/上边界固定压力）；
   - 保持外边界静止，令全部内部网格节点按频率 $f=1.0\ \mathrm{Hz}$、幅值 $A_x=A_y=0.08\ \mathrm{m}$ 的正弦波剧烈周期畸变（最大节点位移 $0.113\ \mathrm{m}$，局部单元体积波动超过 $30\%$），以 $\Delta t=0.04\ \mathrm{s}$ 推进至 $t=1.0\ \mathrm{s}$，分别检验后向 Euler（BE）与 BDF2 格式下精确扫过体积通量（式 6.31）是否将速度与压力扰动严格抑制在机器精度内。
2. **非匹配弹性壁面通道双向 ALE 流固耦合（`ale_channel_fsi`）**：
   - **流体域**：$\Omega_f=[0,4]\times[0.2,1.0]\ \mathrm{m}^2$（初始高度 $H_0=0.8\ \mathrm{m}$，入口平均速度 $U_{\mathrm{mean}}=1.0\ \mathrm{m/s}$，$\mu=0.05\ \mathrm{Pa\cdot s}$，$p_{\mathrm{out}}=0$，$32\times12$ 网格）；
   - **结构域**：平面应变中位对偶 FVM 弹性壁板 $\Omega_s=[0,4]\times[0,0.2]\ \mathrm{m}^2$（厚度 $h_s=0.2\ \mathrm{m}$，$E=50\ \mathrm{Pa},\ \nu=0.3$，受限压缩模量 $M_s=\frac{E(1-\nu)}{(1+\nu)(1-2\nu)}=67.308\ \mathrm{Pa}$，底面固支、左右端 `rollerX` 约束，$24\times6$ 非匹配网格）；
   - **理论参考**：刚性壁 Poiseuille 压降 $\Delta p_{1\mathrm w}=3.593\ \mathrm{Pa}$（网格单元中心跨度）以及一维受限平面应变弹性压缩解析式 $u_{y,\mathrm{1D}}(x)=-p(x)h_s/M_s$。
3. **瞬态双向 ALE+GCL 顶盖驱动弹性底腔（`complex_fsi_cavity_transient_ale`）**：
   - **流体域**：单位方腔 $[0,1]^2\ \mathrm{m}^2$（$20\times20$ 网格，$\rho=1.0,\ \mu=0.05\ \mathrm{Pa\cdot s}$，顶盖速度 $U_{\mathrm{lid}}=1.0\ \mathrm{m/s}$，后向 Euler $\Delta t=0.05\ \mathrm{s}$ 推进 30 步至 $t=1.5\ \mathrm{s}$）；
   - **结构域**：两端固支的弹性底板 $[0,1]\times[-0.15,0]\ \mathrm{m}^2$（$16\times3$ 非匹配网格，$E=250\ \mathrm{Pa},\ \nu=0.3,\ \rho_s=10\ \mathrm{kg/m}^3$，隐式 Newmark $\beta=0.25,\ \gamma=0.5$，Rayleigh 阻尼 $\alpha_M=0.5,\ \beta_K=0.005$），每个时间步内进行带流体/结构状态回滚的隐式双向 ALE+GCL 分区子迭代。
4. **流道内三面非匹配悬臂折板绕流大弯曲（`complex_fsi_baffle_bending`）**：
   - **流体域**：含底部突出切口的通道 $[0,4]\times[0,1]\ \mathrm{m}^2$（多块贴体四边形网格 $16+2+24$ 列、$10+10$ 行；抛物线入口 $U_{\mathrm{mean}}=0.6\ \mathrm{m/s}$、$\rho=1.0,\ \mu=0.02\ \mathrm{Pa\cdot s}\Rightarrow Re=30$，出口 $p=0$；ALE 光顺允许上下壁面沿 $x$ 方向切向滑移以适应折板大弯曲）；
   - **结构域**：底部固支的垂直悬臂折板 $[1.45,1.55]\times[0,0.50]\ \mathrm{m}^2$（$3\times15$ 非匹配网格，$E=2000\ \mathrm{Pa},\ \nu=0.3$），迎风左侧、顶部端面与背风右侧合并为单一三面湿润界面，重点检验**带法向夹角判据的非匹配面力映射**能否自动区分迎风面与背风面载荷而不发生跨面误映射。

#### 2. 数值结果与机理分析

| 算例名称 | 关键定量数值结果 | 解析解或对照 | 守恒性与收敛性能 |
|---|---|---|---|
| `complex_ale_gcl_freestream` | BE 速度误差 `2.26e-14`，BDF2 速度误差 `3.62e-14`，$\max|\Delta p|=1.13\times10^{-13}$ | 精确自由来流 `0.0` | 全局质量不平衡 `5.55e-17` |
| `ale_channel_fsi` | 最大位移 $|\mathbf u|_{\max}=11.06\ \mathrm{mm}$，ALE 压降由 `3.593` 柔化至 `3.587 Pa` | 刚性壁 `3.593 Pa`，1D 压缩参考曲线 | 总力守恒误差 `0.00`，`7` 步 Aitken 收敛 |
| `complex_fsi_cavity_transient_ale` | 底板最大位移：30步中峰值 `0.415 mm`（末步 `0.210 mm`）；末时刻压力水平 $p_0=-0.0199\ \mathrm{Pa}$ | 无参考解；流体面积应恒为 $1\ \mathrm{m^2}$ | 面积误差 $<10^{-14}$，总力误差 `8.5e-15`，步均 Aitken `5.8` 步 |
| `complex_fsi_baffle_bending` | 气动阻力 $F_x=0.964\ \mathrm{N}$，板端挠度 $u_x=76.41\ \mathrm{mm}$，背风回流 $U_{x,\min}=-0.181\ \mathrm{m/s}$ | Timoshenko 悬臂梁估算 `85.99 mm`（差 `11.13%`） | 总力误差 `0.00`，变形网格零反转 |

- **离散 GCL 精度检验（图6.4）**：在内部单元体积波动超过 $30\%$ 的极端变形下，基于精确面扫过体积的 BE 与 BDF2 离散格式均将自由来流速度与压力误差控制在 $10^{-14}$—$10^{-13}$ 机器精度量级，全局质量守恒达 `5.55e-17`；这从根源上消除了动网格虚假质量源对后续瞬态 FSI 压力场的污染。
- **弹性通道双向压降柔化与非匹配总力守恒（图6.5、图6.6）**：流体入口高压将弹性底壁向下压陷（最大位移 $11.06\ \mathrm{mm}$），拉普拉斯光顺将界面变形光滑衰减至静止顶壁，全部流体单元保持正体积和良好正交性；通道有效过流面积的增大反过来使驱动压降由刚性通道的 `3.593 Pa` 柔化至 `3.587 Pa`。图6.6 表明二维中位对偶结构挠度沿程紧贴一维受限压缩解析线，同时界面法向与切向载荷共同引发的微小下游剪切拉伸位移在二维模型中被自然捕捉。
- **瞬态弹性底腔与三面悬臂折板大弯曲（图6.7、图6.8）**：在 `complex_fsi_cavity_transient_ale`（图6.7）中，顶盖带动方腔内形成旋转主涡，压力最高点位于右上角（顶盖推向右壁处），底部压力左低右高。方腔四壁都是给定速度边界，流体面积必须保持不变（式6.34a），因此底板呈 **S 形**：左半上凸、右半下凹（$t=1.5$ s 时约 $\pm0.20\ \mathrm{mm}$，极值位于 $x=0.25$ 与 $0.75\ \mathrm m$），净面积为零。压力水平 $p_0$ 随时间在 $-0.096$ 到 $-0.016\ \mathrm{Pa}$ 之间变化，与相对压力叠加后底部总压力左负右正，近似反对称。30 个瞬态 ALE+GCL 时间步均稳定收敛。该算例没有参考解，精度仍需用时间步与网格收敛确认。在 `complex_fsi_baffle_bending`（图6.8）中，流体在折板迎风面形成高压滞止区、绕过顶端加速并在背风侧分离形成清晰的回流涡（$U_{x,\min}=-0.181\ \mathrm{m/s}$），流体阻力 $F_x=0.964\ \mathrm{N}$ 使折板顶端顺流弯曲达 $76.41\ \mathrm{mm}$（与 Timoshenko 梁估算 `85.99 mm` 量级一致；该估算假设合力沿高度均匀分布，只作量级对照），且切向滑移 ALE 网格在大挠度弯曲下无一单元畸变反转。需要注意端部挠度已达板高的 $15\%$，超出了小变形线弹性的适用范围，本算例只用于检验界面传递与动网格，定量预测应改用几何非线性结构模型。

![动网格大变形几何守恒律自由流验证](../validation/figures/coupling_complex_ale_gcl.svg)

**图6.4** `complex_ale_gcl_freestream`：大振幅内部畸变动网格（位移 $0.113\ \mathrm{m}$、体积变化 $>30\%$）上的 BE 与 BDF2 离散 GCL 自由流保持检验，速度与压力误差均处于 $10^{-14}$—$10^{-13}$ 机器精度。

![双向 ALE 流固耦合变形网格与位移云图](../validation/figures/coupling_fsi_ale_grid.svg)

**图6.5** `ale_channel_fsi`：非匹配弹性通道（$32\times12$ 流体 vs. $24\times6$ 结构）双向 ALE 变形网格与垂直位移分布，拉普拉斯光顺在变形后完整保持边界层网格质量。

![弹性壁面挠度与一维受限平面应变解析解对比](../validation/figures/coupling_fsi_wall.svg)

**图6.6** `ale_channel_fsi` 弹性界面沿程挠度分布与一维受限平面应变压缩参考解 $-p(x)h_s/M_s$ 的对比（总力误差 `0.00`，7 步 Aitken 收敛）。

![瞬态双向 ALE-GCL 弹性底腔流固耦合结果](../validation/figures/coupling_complex_fsi_cavity.svg)

**图6.7** `complex_fsi_cavity_transient_ale`：30 步瞬态双向 ALE+GCL 顶盖驱动弹性底腔：左：$t=1.5$ s 的速度大小与底板变形（放大约96倍）；中：面积守恒约束下的 S 形底板表面位移；右：最大位移与压力水平 $p_0$ 的时程（步均 Aitken `5.8` 步）。

![流道内三面非匹配悬臂折板双向 FSI 弯曲与尾流结果](figures/chap8/res8-fsi-baffle.svg)

**图6.8** `complex_fsi_baffle_bending`：流道内三面非匹配悬臂折板双向 FSI 大弯曲变形（$u_x=76.41\ \mathrm{mm}$）、背风侧回流区（$U_{x,\min}=-0.181\ \mathrm{m/s}$），右图为挠度沿高度的分布与梁估算。

## 7.9 流固热耦合与结构热应力

### 7.9.1 流体和固体能量方程

不可压或低速流体的焓形式能量方程可写为

$$
\frac{\partial(\rho h)}{\partial t}
+\nabla\cdot[\rho(\mathbf U-\mathbf U_g)h]
=\nabla\cdot(k_f\nabla T)+\dot q_f.
\tag{6.36}
$$

固体热传导方程为

$$
\rho_sc_{p,s}\frac{\partial T_s}{\partial t}
=\nabla\cdot(k_s\nabla T_s)+Q_s.
\tag{6.37}
$$

密度、黏度、导热系数和声速若随温度变化，应及时更新。可压缩流应使用一致的总能量或总焓形式，并保留压力功、黏性耗散和 ALE 相对通量。

### 7.9.2 共轭传热界面与无条件稳定调和热导耦合格式

理想热接触界面满足温度连续和热流守恒：

$$
T_f=T_s,
\qquad
-k_f\frac{\partial T_f}{\partial n}
=-k_s\frac{\partial T_s}{\partial n}
\qquad \text{在 }\Gamma_{fs}\text{ 上},
\tag{6.38}
$$

这里两侧使用同一个界面法向和法向导数方向。若分别使用各子域外法线，则应写成 $\mathbf q_f\cdot\mathbf n_f+\mathbf q_s\cdot\mathbf n_s=0$，避免热流符号混淆。

采用湍流壁面函数时，流体侧热流可由壁面函数计算，但它必须与固体侧导热通量在界面收敛时一致。存在接触热阻 $R_c$ 时，温度不再连续，而应满足 $q=(T_f-T_s)/R_c$；辐射、蒸发或冷凝也应加入同一界面能量平衡。

**传统 Dirichlet–Neumann 迭代的稳定性分析。** 设流体侧和固体侧靠近界面的第一层单元中心到界面的法向距离分别为 $\delta_f$、$\delta_s$，定义单侧网格热导率

$$
h_f=\frac{k_f}{\delta_f},
\qquad
h_s=\frac{k_s}{\delta_s}.
$$

若直接采用朴素 Dirichlet–Neumann（流体给定温度 $T_\Gamma^{(k)}$ 求热流 $q^{(k)}$，固体按 $q^{(k)}$ 求新温度 $T_\Gamma^{(k+1)}$），对于厚度分别为 $L_f,L_s$ 的一维稳态双层导热，低频整体误差放大因子为 $\rho_{\mathrm{DN,steady}}=(k_f/L_f)/(k_s/L_s)$；而对于界面高频扰动模态（衰减长度与第一层网格厚度相当），其误差放大因子按局部第一层网格热导率之比缩放：

$$
\rho_{\mathrm{DN,local}}=\left|\frac{h_f}{h_s}\right|
=\frac{k_f/\delta_f}{k_s/\delta_s}.
\tag{6.38a}
$$

当 $h_f>h_s$（或稳态下 $k_f/L_f>k_s/L_s$）时该方向发散；反过来交换角色则放大因子变为倒数，当材料热导率比跨越多个数量级（如金属壁面配空气 $k_s/k_f\sim10^3$ 或绝热层配液态金属 $k_s/k_f\sim10^{-2}$）或边界层网格高度非均匀时，极易出现强烈振荡。

**非正交等效单元温度与重叠段严格守恒调和热导耦合格式。** 在非正交或大变形 ALE 网格上，边界面 $f$ 的精确有限体积外向热流（见第2.5.3节）为 $q_f=h_f(\widetilde T_P-T_{\Gamma,f})$，其中

$$
\widetilde T_P=T_P-\frac{\delta_f}{A_f}(\mathbf H_f\cdot\nabla T_P),
\qquad
h_f=\frac{k_{\mathrm{eff},f}}{\delta_f}
$$

为扣除显式非正交热流偏移后的**等效正交单元温度**（正交网格上 $\mathbf H_f=\mathbf 0$，自动退化为 $\widetilde T_P=T_P$）。在每条流体边 $f_j$ 与固体边 $e_i$ 的几何重叠子段 $L_{ij}$ 上直接求解单段热流平衡（允许包含接触热阻 $R_c\ge0$）：

$$
h_{\mathrm{eff},ij}=\left(\frac1{h_{f,j}}+\frac1{h_{s,i}}+R_c\right)^{-1},
\qquad
q_{ij}=h_{\mathrm{eff},ij}(\widetilde T_{f,j}-\widetilde T_{s,i}),
\tag{6.38b}
$$

再按重叠长度对各面逐段反算唯一对应的两侧界面温度：

$$
T_{\Gamma,f,j}=\widetilde T_{f,j}-\frac{1}{h_{f,j}A_{f,j}}\sum_i L_{ij}\,q_{ij},
\qquad
T_{\Gamma,s,i}=\widetilde T_{s,i}+\frac{1}{h_{s,i}A_{s,i}}\sum_j L_{ij}\,q_{ij}.
\tag{6.38c}
$$

当网格匹配且 $R_c=0$ 时，式（6.38c）立即化简为经典调和热导加权平均 $T_\Gamma=(h_f\widetilde T_f+h_s\widetilde T_s)/(h_f+h_s)$。更重要的是，即使在**强非匹配网格**与**大变形非正交网格**上，将式（6.38c）直接回代至两侧离散热流求和，立得

$$
\sum_j A_{f,j}h_{f,j}(\widetilde T_{f,j}-T_{\Gamma,f,j})
=\sum_{i,j} L_{ij}q_{ij}
=\sum_i A_{s,i}h_{s,i}(T_{\Gamma,s,i}-\widetilde T_{s,i}),
$$

从而在机器精度内严格保证全局离散热流守恒（而先对 $T_s$ 和 $h_s$ 分别平均再代入 $T_\Gamma$ 的朴素公式在非匹配面上会引入 $O(1\%)$ 级非线性平均误差）。因为 $0<\frac{h_f}{h_f+h_s}<1$ 对任意热导率比 $0<k_s/k_f<\infty$ 恒成立，该格式（实现于 `InterfaceMapper::computeConservativeChtTemperatures()`）在任意材料与非匹配网格组合下均无条件收缩且严格守恒。

### 7.9.3 热应变、对偶控制体热应力与流—热—固三场耦合

各向同性线弹性体的热应变为

$$
\boldsymbol\varepsilon_{\mathrm{th}}
=\alpha_T(T-T_{\mathrm{ref}})\mathbf I,
\tag{6.39}
$$

其中 $\alpha_T$ 为线膨胀系数，$T_{\mathrm{ref}}$ 为无热应力参考温度。总机械本构关系变为

$$
\boldsymbol\sigma
=\mathsf C:(\boldsymbol\varepsilon
-\boldsymbol\varepsilon_{\mathrm{th}}
-\boldsymbol\varepsilon_0),
\tag{6.40}
$$

其中 $\boldsymbol\varepsilon_0$ 表示其他初始或本征应变。记二维等效热应力系数

$$
\beta_{\mathrm{th}}=
\begin{cases}
\dfrac{E\alpha_T}{1-\nu}, & \text{平面应力},\\[8pt]
\dfrac{E\alpha_T}{1-2\nu}, & \text{平面应变},
\end{cases}
\qquad
\boldsymbol\sigma_{\mathrm{th}}=\beta_{\mathrm{th}}(T-T_{\mathrm{ref}})
\begin{bmatrix}1&1&0\end{bmatrix}^{\mathrm T}.
\tag{6.40a}
$$

结构方程因此写为

$$
\mathbf M_s\ddot{\mathbf d}
+\mathbf C_s\dot{\mathbf d}
+\mathbf K_s\mathbf d
=\mathbf F_f+\mathbf F_a+\mathbf F_{\mathrm{th}}
+\mathbf F_s^{\mathrm{other}}.
\tag{6.41}
$$

采用第4章的**节点中心中位对偶有限体积法**时，将式（6.40）直接代入对偶控制体内部边界面 $\Gamma_{a,e}$ 的面力通量积分式（5.190），得到与对偶通量刚度严格一致的离散热载荷：

$$
\boxed{
\mathbf F_{\mathrm{th},a}
=-\sum_{e\in\mathcal E_a}\int_{\Gamma_{a,e}}
\mathsf N(\mathbf n)\boldsymbol\sigma_{\mathrm{th}}(\mathbf x)\,\mathrm d\Gamma
}
\tag{6.42}
$$

（若采用 $P_1/Q_1$ 有限元对照格式，则相应为 $\mathbf F_{\mathrm{th},a}^{\mathrm{FEM}}=\sum_{e\in\mathcal E_a}\int_{\Omega_e}\mathbf B_a^{\mathrm T}\boldsymbol\sigma_{\mathrm{th}}\,\mathrm d\Omega$。）式（6.42）的一个重要离散性质是：在均匀温度场下，由于每个闭合对偶控制体满足 $\sum_{s\subset\partial\Omega_a}\mathbf A_s=\mathbf 0$，无外约束结构的自由热膨胀在机器精度内产生**零虚假热应力**，只有受到位移约束或不相容温度梯度时才产生真实热应力。

在完整的**流—热—固（FTSI）三场耦合**中，三个求解器在一个稳态外迭代或瞬态时间层内按如下顺序协同工作：
1. `SimpleSolver` + `EnergyModel` 在流体区域 $\Omega_f$ 求解 $(\mathbf U,P,T_f)$，并计算流体施加于结构的总面力 $\mathbf t_{f\to s}=-\boldsymbol\sigma_f\mathbf n_f=(P\mathbf I-\boldsymbol\tau)\mathbf n_f$、等效单元温度 $\widetilde T_f$ 与界面传热系数 $h_f$；
2. `SolidHeatSolver` 在固体区域 $\Omega_s$ 通过式（6.38b—c）与流体侧执行重叠段严格守恒共轭传热耦合，求得收敛的固体温度场 $T_s$；
3. 将单元中心温度 $T_s$ 插值到结构节点：固体导热网格与结构网格重合时直接取 `SolidHeatSolver::nodalTemperature()`，它在全部外边界节点融合边界温度 $T_b$ 以消除外推误差；两套网格不同时由单元中心场做面积/距离加权插值（不含边界值融合）。节点温度传递给 `ElasticSolver`，同时将流体面力 $\mathbf t_{f\to s}$ 经重叠段守恒映射器式（6.35b）传给结构界面；
4. `ElasticSolver` 组装式（6.42）热载荷与流体机械载荷，求解热—机联合位移 $\mathbf d_s$ 与总应力 $\boldsymbol\sigma=\mathbf D\boldsymbol\varepsilon-\boldsymbol\sigma_{\mathrm{th}}$；
5. 若启用双向几何反馈，将松弛后的结构位移同步传递并**协同变形流体网格 $\Omega_f$ 与固体导热网格 $\Omega_{T,s}$**，同时刷新变形构形上的流体—固热几何映射器 `flowToHeat`（保持界面几何缝隙为零），重复外迭代直至流、热、固界面残差同时满足收敛判据。

### 7.9.4 共轭传热与流—热—固三场耦合算例描述与结果分析

为检验式（6.38b—c）重叠段守恒调和热导共轭传热（CHT）格式、封闭曲面非正交非匹配 CHT 映射，以及式（6.42）对偶面热应力载荷与**流体—固热网格双域协同变形** FTSI 算法的精确性，本节剖析 5 个递进难度的耦合基准算例。

#### 1. 算例几何、物性与参考解描述

1. **双层复合导热匹配网格 CHT 解析验证（`cht_matching_exact`）**：
   - 流体域 $\Omega_f=[0,4]\times[0.5,1.0]\ \mathrm{m}^2$（$k_f=1.0\ \mathrm{W/(m\cdot K)},\ U_{\mathrm{mean}}=0.2\ \mathrm{m/s},\ T_{\mathrm{top}}=300\ \mathrm{K}$，进出口温度零梯度）与加热固体平板 $\Omega_s=[0,4]\times[0,0.5]\ \mathrm{m}^2$（$k_s=4.0\ \mathrm{W/(m\cdot K)},\ T_{\mathrm{bot}}=400\ \mathrm{K}$，左右绝热）均采用匹配 $24\times10$ 网格；
   - 精确分段线性解析解为 $T(y)=400-40y\ (y\le0.5)$ 与 $T(y)=380-160(y-0.5)\ (y\ge0.5)$，给出 $T_\Gamma=380.000\ \mathrm{K}$、均匀热流 $q''=160.0\ \mathrm{W/m}^2$、总换热量 $Q=640.000\ \mathrm{W}$ 以及精确的 $4:1$ 界面温度斜率突变。
2. **非匹配网格强迫对流—导热 CHT（`cht_nonmatching_convection`）**：
   - 将流体网格与固体网格改为互不匹配的 $32\times12$ 与 $19\times8$，并在流体入口施加冷来流 $T_{\mathrm{in}}=300\ \mathrm{K}$、$U_{\mathrm{mean}}=0.5\ \mathrm{m/s}$，形成沿程发展的流体热边界层与固体前缘二维轴向导热冷却效应。
3. **横掠加热厚壁圆柱封闭曲面非匹配 CHT（`complex_cht_heated_cylinder`）**：
   - **流体域**：极坐标 O 型贴体网格 $r\in[0.50,\,4.50]\ \mathrm{m}$（周向 $64$ 段、径向 $26$ 层、拉伸比 $1.10$），$\rho=1.0,\ \mu=0.05,\ c_p=2.0,\ k_f=0.1\Rightarrow Re_D=20,\ Pr=1.0$，来流 $U_{\mathrm{in}}=1.0\ \mathrm{m/s},\ T_{\mathrm{in}}=300\ \mathrm{K}$；
   - **固体域**：内部厚壁圆环 $r\in[0.25,\,0.50]\ \mathrm{m}$（周向 $48$ 段、径向 $8$ 层，$k_s=1.0\ \mathrm{W/(m\cdot K)}$，内壁恒温 $T_{\mathrm{inner}}=400\ \mathrm{K}$），外圆柱面与流体柱面构成 $64$ vs. $48$ **封闭曲线非匹配共轭界面**。
4. **加热弹性通道流—热—固三场耦合（`heated_channel_thermoelastic_ftsi`）**：
   - 冷层流 $\Omega_f=[0,4]\times[0.5,1.0]\ \mathrm{m}^2$（$32\times10$ 网格，$H_0=0.5\ \mathrm{m},\ U_{\mathrm{mean}}=0.5\ \mathrm{m/s},\ k_f=1.0,\ \mu=0.05,\ T_{\mathrm{in}}=T_{\mathrm{top}}=300\ \mathrm{K}$）冷却底部加热热弹性板 $\Omega_s=[0,4]\times[0,0.5]\ \mathrm{m}^2$（$24\times8$ 非匹配网格，$k_s=4.0,\ T_{\mathrm{bot}}=400\ \mathrm{K},\ E=2000\ \mathrm{Pa},\ \nu=0.25,\ \alpha_T=4\times10^{-4}\ \mathrm{K}^{-1},\ T_{\mathrm{ref}}=300\ \mathrm{K}$，底面固支、左右端 `rollerX`）；
   - 一维受限平面应变热弹性抬升解析式为 $u_{y,\mathrm{ref}}(x)=\frac{1+\nu}{1-\nu}\alpha_T\int_0^{h_s}(T_s-T_{\mathrm{ref}})\,\mathrm dy-\frac{h_s}{M_s}p(x)$（$M_s=2400\ \mathrm{Pa}$），在充分发展出口处预测热抬升参考值 `29.64 mm`（纯粹一维极限 $30.00\ \mathrm{mm}$）。
5. **冷横流中加热柔性悬臂翅片三场双域协同变形 FTSI（`complex_ftsi_heated_fin`）**：
   - 采用与 `complex_fsi_baffle_bending` 相同的流道与三面突出悬臂翅片几何（$[1.45,1.55]\times[0,0.50]\ \mathrm{m}^2$，$3\times15$ 固体网格）；流体侧 $U_{\mathrm{mean}}=0.6\ \mathrm{m/s},\ \mu=0.02,\ c_p=2.0,\ k_f=0.1,\ T_{\mathrm{in}}=300\ \mathrm{K}$；固体侧 $k_s=2.0\ \mathrm{W/(m\cdot K)},\ T_{\mathrm{bot}}=400\ \mathrm{K},\ E=2000\ \mathrm{Pa},\ \nu=0.3,\ \alpha_T=2.5\times10^{-4}\ \mathrm{K}^{-1},\ T_{\mathrm{ref}}=300\ \mathrm{K}$；启用 `deform_solid_heat_mesh = true`，在每次外迭代中同步变形流体网格与固体导热网格并实时重建流—热映射器。

#### 2. 数值结果与机理分析

| 算例名称 | 核心定量结果 | 解析/理论参考 | 守恒误差与收敛性 |
|---|---|---|---|
| `cht_matching_exact` | $T_\Gamma=379.99995\ \mathrm{K}$，$Q_s=640.002\ \mathrm{W}$，最大逐点温差 `5.24e-6 K` | $T_\Gamma=380.000\ \mathrm{K}$，$Q=640.000\ \mathrm{W}$，斜率比 $4:1$ | 热流不平衡 `1.78e-16`（139 步） |
| `cht_nonmatching_convection` | $T_\Gamma$ 沿程 `359.35 -> 380.00 K`，$Q_s=-Q_f=710.702\ \mathrm{W}$（较 1D 强化 `+11.0%`） | 下游渐近收敛至 1D 精确剖面 | 热流不平衡 `2.24e-15`（127 步） |
| `complex_cht_heated_cylinder` | $T_{\mathrm{stag}}=386.0\ \mathrm{K}<T_{\mathrm{wake}}=395.7\ \mathrm{K}$，$\overline{Nu}=2.960$，$Nu_{\mathrm{stag}}/Nu_{\mathrm{wake}}=4.35$ | 低 $Re$ 圆柱绕流经验关联 $\overline{Nu}\approx2.55$ | 曲面非正交热流不平衡 `2.46e-6` |
| `heated_channel_thermoelastic_ftsi` | 热弹性抬升 $u_y: 26.03\to29.62\ \mathrm{mm}$，平均固体温 `375.95 K` | 1D 出口参考 `29.64 mm`（相对差 `0.059%`） | CHT 不平衡 `7.81e-16`，力误差 `0.00`，`5` 步外迭代 |
| `complex_ftsi_heated_fin` | 翅片端部位移 `(82.68, +13.02) mm`，$T_{\mathrm{wind}}=377.3\ \mathrm{K}<T_{\mathrm{lee}}=377.7\ \mathrm{K}$ | 气动弯曲（相对冷态 `76.41 mm`）叠加轴向热膨胀 | 流—热界面几何缝隙 `5.0e-13 m`，CHT 不平衡 `4.22e-7` |

- **平直与封闭曲面非匹配 CHT 守恒精度（图6.9—图6.11）**：图6.9 与图6.10 显示，在 `cht_matching_exact` 中温度剖面精确复现 $y=0.5$ 处的 $4:1$ 导热系数斜率突变（最大误差 `5.24e-6 K`）；在 `cht_nonmatching_convection` 中，冷来流入口冲刷使前缘界面温度被拉低至 `359.35 K`，局部热流突破 $400\ \mathrm{W/m}^2$，总换热量增至 `710.702 W`，而非匹配重叠段调和格式仍实现 `2.24e-15` 机器精度级热流守恒。在更具挑战的封闭曲线非匹配网格 `complex_cht_heated_cylinder`（图6.11）中，前驻点薄热边界层带来极强对流冷却，使壁面温度低于尾流回流区近 $10\ \mathrm{K}$（$386.0\ \mathrm{K}$ vs. $395.7\ \mathrm{K}$），局部 Nusselt 数呈现 $Nu_{\mathrm{stag}}/Nu_{\mathrm{wake}}=4.35$ 的显著周向非均匀性，全周非正交热流不平衡仍低至 `2.46e-6`。
- **热膨胀主导的流道收缩效应与双域协同变形（图6.12—图6.14）**：与纯水力 FSI 中流压下压壁面相反，在 `heated_channel_thermoelastic_ftsi`（图6.12、图6.13）中热膨胀占主导，将整个流固界面向上抬升 `26.03 -> 29.62 mm`（出口与一维受限解析参考 `29.64 mm` 仅差 `0.059%`），迫使流体通道收缩并加快下游流速，5 步三场外迭代即同时实现 CHT 不平衡 `7.81e-16` 与 FSI 力误差 `0.00`（位移残差 `5.41e-8`）。在 `complex_ftsi_heated_fin`（图6.14）中，加热柔性翅片在大挠度弯曲的同时发生显著的轴向热伸长（端部综合位移 `(82.68, +13.02) mm`，热伸长使翅片更高、阻塞比和受流力臂增大，水平弯曲略大于冷态折板的 `76.41 mm`）；由于求解器同步协同变形流体网格与固体导热网格并刷新映射，变形后流—热界面几何缝隙保持在 `5.0e-13 m`，准确分辨出迎风面（`377.3 K`）强于背风面（`377.7 K`）的非对称冷却特征。

![匹配与非匹配网格通道共轭传热温度场云图](../validation/figures/coupling_cht_contour.svg)

**图6.9** `cht_matching_exact`（上）与 `cht_nonmatching_convection`（下）二维多区域共轭传热温度云图：前者等温线严格水平且清晰展示 $4:1$ 梯度折转，后者完整呈现前缘冷边界层发展与固体轴向共轭冷却。

![通道共轭传热竖向温度剖面与分段线性解析解对比](../validation/figures/coupling_cht_vertical.svg)

**图6.10** CHT 竖向温度剖面与分段线性解析解对比：匹配工况逐点最大误差仅 $5.24\times10^{-6}\ \mathrm{K}$，非匹配对流工况沿程由入口逐渐升温并在出口趋近充分发展渐近解。

![横掠加热圆柱封闭曲面非匹配网格共轭传热结果](../validation/figures/coupling_complex_cht_cylinder.svg)

**图6.11** `complex_cht_heated_cylinder`：64 vs. 48 封闭曲线非匹配网格横掠加热圆柱的温度场、流线及圆周局部 Nusselt 数分布（$Re_D=20,\ Pr=1,\ \overline{Nu}=2.960,\ Nu_{\mathrm{stag}}/Nu_{\mathrm{wake}}=4.35$）。

![加热弹性通道流-热-固三场协同变形耦合云图](../validation/figures/coupling_ftsi_contour.svg)

**图6.12** `heated_channel_thermoelastic_ftsi` 三场协同变形耦合结果：展示变形收敛构形上的温度场、收缩加速的流体速度场及受横向热压缩主导的固体 von Mises 热应力场。

![加热弹性通道热弹性壁面抬升与一维解析参考对比](../validation/figures/coupling_ftsi_wall.svg)

**图6.13** `heated_channel_thermoelastic_ftsi` 沿程界面垂直热抬升位移与一维受限平面应变热弹性参考解的对比（出口实测 `29.62 mm` vs. 参考 `29.64 mm`，误差 `0.059%`）。

![加热柔性翅片三场协同变形 FTSI 结果](../validation/figures/coupling_complex_ftsi_fin.svg)

**图6.14** `complex_ftsi_heated_fin`：流场与固体导热网格双域协同变形（界面缝隙 `5.0e-13 m`）的三场 FTSI 耦合结果，同时呈现大挠度气动弯曲（`82.68 mm`）、热伸长（`+13.02 mm`）与迎风/背风非对称传热。

## 7.10 统一分区求解与多速率策略

### 7.10.1 求解策略比较

| 策略 | 时间层内数据交换 | 优点 | 主要风险或成本 |
|---|---|---|---|
| 单向耦合 | 只沿一个方向传递一次 | 成本低、稳定、实现简单 | 无法描述反馈作用 |
| 双向松耦合 | 每步一次或少量交换 | 可复用独立求解器，易于并行 | 时间滞后、能量误差、强耦合失稳 |
| 双向紧耦合 | 每步多次 Picard 或 quasi-Newton 迭代 | 界面一致性好，适合强耦合 | 每步成本高，需要松弛和收敛控制 |
| 整体耦合 | 所有变量同步求解 | 可避免分区外迭代，耦合一致 | 矩阵大、非对称、预条件和软件开发困难 |

整体耦合不保证总计算时间一定更短。它能减少或消除分区外迭代，但可能增加单次线性求解和内存成本。选择策略时应比较达到同一界面残差和物理精度所需的总成本。

### 7.10.2 附加质量与 Picard 松弛

轻质结构与稠密流体耦合时，结构微小加速度会带动显著流体惯性，形成很强的附加质量效应。传统串行显式分区即使各子域单独稳定，也可能在耦合后失稳；简单增大结构质量或减小时间步只是数值处理，不能替代物理模型和耦合算法改进。

定义结构界面位移的定点残差

$$
\mathbf r^{(k)}
=\mathcal H(\mathcal F(\mathbf d_\Gamma^{(k)}))
-\mathbf d_\Gamma^{(k)},
\tag{6.55}
$$

其中 $\mathcal F$ 表示结构位移经流场求解产生的载荷，$\mathcal H$ 表示结构求解返回的新位移。固定点松弛更新为

$$
\mathbf d_\Gamma^{(k+1)}
=\mathbf d_\Gamma^{(k)}+\omega_k\mathbf r^{(k)}.
\tag{6.56}
$$

Aitken 动态松弛可写为

$$
\omega_k=-\omega_{k-1}
\frac{(\mathbf r^{(k-1)})^{\mathrm T}
(\mathbf r^{(k)}-\mathbf r^{(k-1)})}
{\|\mathbf r^{(k)}-\mathbf r^{(k-1)}\|_2^2},
\tag{6.57}
$$

并应对 $\omega_k$ 设置合理上下限、处理分母过小，必要时退回固定松弛。强耦合问题还可采用接口 quasi-Newton、Anderson 加速或整体 Newton 方法。松弛因子越小不一定越好：它能改善稳定性，却会显著增加耦合迭代成本。

### 7.10.3 多速率时间推进

设声学同步时间步与结构子步满足

$$
\Delta t_a=m\Delta t_s,
\qquad m\in\mathbb N.
\tag{6.58}
$$

在 $[t_0,t_0+\Delta t_a]$ 内，结构执行 $m$ 个子步，声场在同步时刻推进一次。结构子步所需声压可用已知声学时间层插值：

$$
p'(t)\approx\sum_{\ell}p'_\ell L_\ell(t),
\tag{6.59}
$$

其中 $L_\ell$ 为时间插值基函数。声场所需的结构加速度可在同步区间累积、平均或用相容的高阶时间重构获得。

多速率实现应遵守：

- 每个子域的实际步长都满足自身稳定性和精度要求；
- 所有子域在同步时刻对齐，避免一个求解器使用另一求解器尚未计算的未来值；
- 时间插值阶数与子域时间格式相容，谨慎使用高阶外推；
- 压力和加速度的时间映射尽量保持界面功一致；
- 多速率结果与统一小时间步结果进行时间收敛比较。

若声学步长反而比结构步长更小，可交换子步角色或选择共同同步周期。简单取所有子域最小时间步最稳健但成本最高；盲目使用超过局部稳定上限的“最优步长”则不可接受。

### 7.10.4 界面与耦合收敛判据

耦合收敛不能只看某个子域的内部残差。可组合使用界面运动、力、温度和热流残差：

$$
\eta_\Gamma=\max\left\{
\frac{\|\mathbf r_d\|}{d_{\mathrm{ref}}},
\frac{\|\mathbf r_t\|}{F_{\mathrm{ref}}},
\frac{\|\mathbf r_T\|}{T_{\mathrm{ref}}},
\frac{\|\mathbf r_q\|}{q_{\mathrm{ref}}}
\right\},
\tag{6.60}
$$

并同时检查各场位移、声压、速度和温度在相邻耦合迭代间的变化。参考尺度应与当前问题一致，避免在零载荷或零位移时使用不稳定的相对误差。

每个时间步结束还应检查：

- 流体质量、动量和能量残差；
- 结构动力平衡和约束反力；
- 声学连续性、状态关系和人工边界残差；
- 界面总力、总力矩、热流和功率；
- GCL、网格质量和多速率同步误差。

### 7.10.5 多区域多物理场耦合求解器的软件架构设计

为将上述各类耦合算法统一落地到可扩展的求解器框架中，本项目代码在 `src/heat/`、`src/neutron/` 与 `src/coupling/` 目录下实现了模块化的**多区域分区耦合架构**，其核心组件与职责如下：

```text
                        +-------------------------------------+
                        |    CoupledSolver (physics=coupled)  |
                        |  - 读取耦合类型与多区域配置          |
                        |  - 管理外迭代 / 瞬态隐式子迭代       |
                        |  - Aitken 动态松弛 & 全局守恒监控    |
                        +------------------+------------------+
                                           |
            +------------------------------+------------------------------+
            |                              |                              |
            v                              v                              v
  +-------------------+        +------------------------+       +--------------------+
  |  Region Solvers   |        |    InterfaceMapper     |       |  ALE Mesh Smoother |
  | - SimpleSolver    | <----> | - 曲线/双面重叠段 CHT  | <---> | - 滑移壁面拉普拉斯 |
  | - SolidHeatSolver |        | - 总力守恒面-节点力投影 |       | - 扫过体积精确 GCL |
  | - ElasticSolver   |        | - 节点-面运动学线性插值 |       | - FTSI 流热协同变形|
  | - AcousticSolver  |        | - 多边形裁剪体-体守恒  |       +--------------------+
  | - NeutronSolver   |        +------------------------+
  +-------------------+
```

1. **独立物理求解器封装与耦合接口**：每个物理求解器保持完整独立运行能力，同时暴露标准耦合读写接口：
   - `SimpleSolver`：支持不可压缩/Boussinesq/可压缩流动与被动或变物性传热、多相流、多组分反应和 RANS 湍流，提供含湍流切应力的边界总面力、非正交等效单元温度 $\widetilde T_P$、含湍流热导率的界面热流、单元中心 $(\mathbf U,P,T,\rho,c)$ 读取、在线 Curle 偶极子积分、状态保存/回滚，以及含精确扫过体积离散 GCL 的 ALE 动网格接口；
   - `SolidHeatSolver`：面向固体区域的单元中心 FVM 稳态/瞬态热传导求解器，默认启用距离加权调和导热系数插值，支持固定温度、绝热、固定热流、隐式 Robin 及非正交守恒共轭传热界面条件、协同几何变形、全边界一致节点温度插值与边界热流输出；
   - `ElasticSolver`（节点中心中位对偶 FVM，支持 `finite_element` 对照）：提供外部节点力注入、节点温度场注入（自动重装对偶面热应力载荷与热弹性应变能）、封闭流体域的体积约束与压力水平求解、厚度 $h$ 支持、定步长 Newmark 有效矩阵缓存分解、稳态/瞬态状态保存回滚与界面运动学读取；
   - `AcousticSolver`（节点中心中位对偶 FVM，支持 `finite_element` 对照）：提供空间非均匀单元背景 $(\rho_0,c_0,\mathbf M)$ 实时更新与算子重装、逐面振动壁法向加速度注入、在线内存 Curle 偶极子与压力时间导数体声源注入、Gauss 点质点振速真实物理声能计算以及状态保存回滚；
   - `NeutronSolver`：提供多群扩散/$S_N$ 本征值、固定源、瞬态动力学与 8 组对流缓发先驱核求解，暴露逐单元温度/密度反馈截面更新、流场速度导入、裂变热源密度导出及瞬态状态保存/回滚接口。
2. **几何映射器 `InterfaceMapper`**：基于局部切向投影与法向对置筛查，统一支持直线、封闭曲线（如加热圆柱）与双面折板（如悬臂薄板/翅片）的非匹配界面映射，提供四类算子：重叠段守恒 CHT 温度消元、形函数加权面力投影（总力守恒）、节点到面心/节点的运动学线性插值，以及体积映射（Sutherland–Hodgman 二维凸多边形裁剪的守恒映射，和点在单元内的反距离加权插值）。
3. **统一协调器 `CoupledSolver`**：通过 `physics = coupled` 与 `coupling_type` 统一调度 8 种耦合模式——`flow_heat`（CHT）、`flow_structure`（稳态/瞬态 ALE-FSI）、`flow_acoustic`（热折射/剪切流/在线偶极子气动声学）、`structure_acoustic`（振动声学）、`flow_heat_structure`（流热协同变形 FTSI）、`neutron_flow_heat_msr`（别名 `msr`，熔盐堆 N–TH）、`neutron_flow_heat_pwr`（别名 `pwr`，压水堆 N–TH）以及 `ale_gcl`（动网格几何守恒自由流检验），自动管理单向/松耦合/紧耦合（Picard + Aitken 动态松弛）迭代并输出各子域 Tecplot 云图与统一诊断表 `coupling_history.csv`。

## 7.11 综合验证、能量与常见错误

### 7.11.1 分层验证算例

复杂耦合计算应分层验证，而不是直接比较一张最终云图。

1. **背景流场**：验证网格、湍流模型、动网格自由流保持和 GCL。
2. **声场**：用静止介质平面波、球面波或单极子验证声速、波长、数值色散和吸收边界反射（若扩展实现了 PML 或 Tam 条件，同样要测）。
3. **流声耦合**：检查均匀平均流下声波对流和折射，以及不可压压力源项的时间层一致性。
4. **流固耦合**：用活塞、弹性腔体或标准弹性构件验证界面位移、总力、附加质量和能量。
5. **共轭传热**：用一维双层导热和给定对流系数验证温度连续、热流守恒和接触热阻。
6. **热应力**：用自由热膨胀和完全约束热应力检查参考温度及符号。
7. **结构声耦合**：用振动活塞辐射、耦合腔体模态或解析阻抗验证第8章的式（8.35）和式（8.36）。
8. **多速率与完整系统**：与统一小时间步、整体耦合或高保真参考解比较，并执行网格和时间步收敛。

声压后处理可使用

$$
p_{\mathrm{rms}}=\sqrt{\frac1{T_s}\int_{t_1}^{t_1+T_s}p'^2\,\mathrm dt},
\qquad
SPL=20\log_{10}\left(\frac{p_{\mathrm{rms}}}{p_{\mathrm{ref}}}\right),
\tag{6.61}
$$

其中空气声学常取 $p_{\mathrm{ref}}=20\,\mu\mathrm{Pa}$，水声学常取 $1\,\mu\mathrm{Pa}$。采样时间必须覆盖足够周期，频谱分析还应说明窗函数、频率分辨率和泄漏控制。

### 7.11.2 能量与守恒检查

线性声场的扰动能量可近似写为

$$
E_a=\frac12\int_{\Omega_a}
\left(\frac{p'^2}{\rho_0c^2}+\rho_0|\mathbf u'|^2\right)\mathrm d\Omega.
\tag{6.62}
$$

结构机械能包括动能和应变能。对于无外加功、无阻尼的理想结构声系统，两者总和应只在界面间转移；若采用显式松耦合，能量漂移往往比位移误差更早暴露时间层不一致。

流固热耦合还需分别检查热量和机械功，不能把热能与声能不加区分地合并。人工边界会带走物理上离开计算域的能量，PML 的吸收属于预期出流，不应误判为数值不守恒；但内部区域与 PML 界面的能通量仍应与吸收层衰减相符。

### 7.11.3 常见错误

1. 把水动力压力 $P$ 与声压 $p'$ 混为一谈，或在结构载荷中重复加入总压力；
2. 流声分解中忽略 $\partial P/\partial t$，却仍直接使用 $p'=c^2\rho'$；
3. 用一阶迎风长时间传播声波，导致幅值和相位严重衰减；
4. 把零梯度或固定压力边界当成普适无反射边界；
5. PML 吸收系数在内部界面不为零，或辅助变量与主变量时间层不同步；
6. 流固界面只匹配压力大小，不检查黏性力、总力矩和虚功；
7. 网格速度未满足 GCL，引起自由流压力振荡；
8. 非匹配网格位移和力采用互不共轭的映射，产生虚假界面能量；
9. 共轭传热中两侧使用不同法向却仍直接比较带符号热流；
10. 自由均匀热膨胀产生非零热应力，通常是参考温度或边界条件错误；
11. 结构声耦合只施加声压载荷，遗漏声学侧的法向加速度边界；
12. 紧耦合只检查子域残差，不检查界面残差；
13. 强流固耦合出现发散时只盲目减小结构时间步，不分析附加质量和分区稳定性；
14. 多速率插值使用未来值或不一致外推，造成非因果更新和能量漂移；
15. 只展示收敛后的位移或声压云图，没有网格、时间步和守恒验证。
16. 封闭不可压流体域中沿用固定参考单元压力的分区迭代而不约束流体面积：参考单元成为隐性质量源，结构整体鼓出或凹陷，而耦合残差和力守恒检查仍然全部通过。应检查流体面积（体积）是否守恒，并按式（6.34a—c）确定压力水平。

## 本章小结

- 共轭传热要求温度或接触热阻关系与法向热流平衡同时成立；在非匹配界面上必须按真实重叠段积分。
- 调和热导来自两侧半单元热阻串联，既给出正确的界面温度，也避免简单 Dirichlet–Neumann 迭代对导热系数比的敏感性。
- 热应变不是机械应变。结构总应力由 $\boldsymbol\varepsilon-\boldsymbol\varepsilon_{\mathrm{th}}$ 决定，自由均匀膨胀应产生零虚假热应力。
- 完整 FTSI 需要同步更新流体网格与固体导热网格，并同时检查热量、机械功、总力、GCL 与界面几何间隙。

## 本章习题

1. 推导无滑移流固界面的位移、速度与面力条件，并说明滑移模型应修改哪一项。
2. 解释为什么面扫过体积比任意瞬时 $\mathbf U_g\cdot\mathbf A$ 更适合构造 GCL。
3. 从一维稳态双层导热推导调和热导界面温度，并推广到含接触热阻的情形。
4. 证明式（6.38b—c）在匹配与非匹配界面上的全局热流守恒。
5. 分析传统 Dirichlet–Neumann 迭代在 $h_f/h_s>1$ 与 $h_f/h_s<1$ 时交换边界角色的稳定性。
6. 推导平面应力和平面应变的热应力系数，并解释完全约束均匀加热时的应力方向。
7. 设计自由热膨胀、完全约束热膨胀和线性温度梯度三组结构验证。
8. 以 `complex_ftsi_heated_fin` 为例，列出每次外迭代后需要重建的几何映射和守恒检查。

## 延伸阅读

1. Patankar, S. V. *Numerical Heat Transfer and Fluid Flow*. Hemisphere, 1980.
2. Donea, J., Huerta, A., Ponthot, J.-Ph., and Rodríguez-Ferran, A. Arbitrary Lagrangian–Eulerian methods. In *Encyclopedia of Computational Mechanics*, Wiley, 2004.
3. Felippa, C. A., Park, K. C., and Farhat, C. Partitioned analysis of coupled mechanical systems. *Computer Methods in Applied Mechanics and Engineering*, 2001, 190: 3247–3270.
4. Badia, S., Nobile, F., and Vergara, C. Fluid–structure partitioned procedures based on Robin transmission conditions. *Journal of Computational Physics*, 2008, 227: 7027–7051.
5. Zienkiewicz, O. C., Taylor, R. L., and Zhu, J. Z. *The Finite Element Method: Its Basis and Fundamentals*. 7th ed., Butterworth-Heinemann, 2013.
6. Bathe, K. J. *Finite Element Procedures*. Prentice Hall, 1996.
7. Küttler, U., Förster, C., and Wall, W. A. A solution for the incompressibility dilemma in partitioned fluid–structure interaction with pure Dirichlet fluid domains. *Computational Mechanics*, 2006, 38: 417–429.
