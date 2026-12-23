# 第3章（续）多组分流动与化学反应

多组分流动通常假设各组分在分子尺度上充分混合，重点描述浓度扩散、混合物物性和化学反应。它可以在压力基有限体积框架中求解，但需要增加组分质量分数方程、扩散通量修正和化学反应源项。

本章依次介绍多组分输运和化学反应模型，包括总包与基元机理、层流火焰、湍流燃烧模型以及化学源项的离散。章节和公式编号沿用第3章（续）的原编号（第3.11—3.12节），以便与配套讲义和验证资料对照；多相流（第3.8—3.10节）见 `Chap3-2-SIMPLE-scheme-multiphase.md`。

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


**程序中的组分方程离散要点。**

1. **扩散系数与湍流。**第 $k$ 个组分的有效扩散系数 $\Gamma_k=\rho D_{k,mix}+\mu_t/Sc_t$，$Sc_t=$ `turbulent_schmidt`（缺省 0.7），$D_{k,mix}$ 由材料模块随局部温度、压力和组成更新。
2. **对流与时间。**每个组分方程用与动量、湍流相同的通用输运装配器：二阶迎风延迟校正（`species_second_order = true`，缺省）+ 可选梯度限制器（`gradient_limiter`），亚松弛因子 `species_relaxation`（缺省 0.7），时间项为 Euler 或 BDF2。对流通量使用 SIMPLE 的质量通量，所以组分总和与质量守恒相容。
3. **不使用 Hessian 偏斜修正。**第3.2.7节介绍的偏斜修正是一项对每个组分独立计算的显式通量；而式（5.149a）的闭合要求所有组分的扩散通量在每个面上相加为零，偏斜项若只加到前 $N-1$ 个组分，会破坏 $\sum_k\mathbf j_k=0$。因此组分方程仍只采用过松弛非正交修正（修正通量由 $\nabla y_k$ 的面线性插值得到，与 $\sum_kJ_{k,f}=0$ 的构造使用同一面梯度），在非结构网格的强偏斜区域，组分扩散的二阶精度因此可能低于动量方程。
4. **状态更新。**每次外迭代先更新物性并构造修正通量，再解 $N-1$ 个方程，最后由 $y_N=1-\sum_{k<N}y_k$ 得到背景组分，并检查 $\max|\sum y_k-1|$、质量分数最小/最大值。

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
   - **算例描述**：(a) `ms_nozzle` 将第3.7.6节收敛喷管扩展为 $\mathrm{He}\text{–}\mathrm{O_2}\text{–}\mathrm{N_2}$ 三元理想气体（质量分数 $5\%/22\%/73\%$，轻质氦气将混合比热比提升至 $\gamma=1.448$、气体常数增大至 $R_{\mathrm{mix}}=377.7\ \mathrm{J/(kg\cdot K)}$），入口 $120\ \mathrm{m/s}, 300\ \mathrm{K}$（$M\approx0.30$），出口按多组分等熵关系加速至 $M\approx0.82$；(b) `enthalpy_diffusion` 构造长 $0.1\ \mathrm{m}$ 零流速变密度一维管段，两端固定 $T(0)=300\ \mathrm{K}, y_A(0)=0.9$ 与 $T(0.1)=600\ \mathrm{K}, y_A(0.1)=0.1$，设等摩尔质量、等导热系数（$\lambda=0.04$）与等扩散系数（$D=5\times10^{-5}$），唯独两物种比热相差两倍（$c_{p,A}=2000\ne c_{p,B}=1000\ \mathrm{J/(kg\cdot K)}$），用于孤立检验式（5.144）中的组分焓扩散项 $-\nabla\cdot\sum_k h_k\mathbf j_k$。
   - **结果与分析**：如图5.18所示，`ms_nozzle` 细网格压力与温度相对 $L_2$ 误差分别为 **$0.926\%$** 与 **$0.0517\%$**，质量不平衡 $8.88\times10^{-16}$。如图5.19所示，在 `enthalpy_diffusion` 中，虽然宏观速度为零且 $\mathbf j_A+\mathbf j_B=0$，但高比热组分 $A$ 向高温侧扩散、低比热组分 $B$ 向低温侧扩散的净焓输运导致中点静温较纯导热直线显著下凹 **$-29.35\ \mathrm{K}$**！求解器与独立耦合变密度 BVP 解析参考解的高度吻合（温度 $L_2=4.14\times10^{-5}$、组分 $L_2=7.72\times10^{-5}$）证明了保守型内部面焓扩散通量组装的精确性。

| 多组分验证算例 | 网格与物理机制 | 关键误差指标 | 实测阶 / 归一守恒 |
|---|---|---:|---|
| 二元 Stefan 管（`stefan_*`） | 40 / 80 / 160 单元，Stefan 对流—扩散 | 细网 $L_2=3.423\times10^{-5}$ | 收敛阶 $2.025$，$\max|\sum y_k-1|=0$ |
| 不等扩散通量修正（`correction_*`） | 40 / 80 / 160 单元，$D_A/D_B=4$ 零和修正 | 细网 $L_2=4.136\times10^{-5}$ | 收敛阶 $1.999$，$\max|\sum y_k-1|=0$ |
| 三组分瞬态扩散（`diffusion_*`） | 50 / 100 / 200 单元，BDF2 误差函数 | 细网 $L_2=2.283\times10^{-4}$ | 收敛阶 $2.027$，$\max|\sum y_k-1|=0$ |
| 空气 Wilke 物性（`air_properties`） | $\mathrm{N_2/O_2}$ 理想气体混合规则 | 物性误差 $\le 3.04\times10^{-13}$ | 机器精度校验 |
| 三元可压缩喷管（`ms_nozzle`） | $\mathrm{He}\text{–}\mathrm{O_2}\text{–}\mathrm{N_2}$ 变物性等熵流 | $p\ L_2=0.926\%$，$T\ L_2=0.0517\%$ | 质量不平衡 $8.88\times10^{-16}$ |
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
   - **结果与分析**：如图5.21所示，数值解清晰再现了从入口交界处向对称轴闭合的无限快反应火焰面轮廓，守恒标量混合分数 $Z$ 的全场相对 $L_2$ 误差为 **$0.817\%$**，温升 $\Delta T$ 的相对 $L_2$ 误差为 **$1.173\%$**，质量不平衡为 $4.63\times10^{-18}$。

![二维 Burke–Schumann 扩散火焰温度与产物云图及解析火焰面](../validation/figures/reacting_burke_schumann_contour.svg)

**图5.21** 二维平面 Burke–Schumann 层流扩散火焰温度、产物云图与解析火焰面位置对比（混合分数 $Z$ 相对 $L_2=0.817\%$，温升 $L_2=1.173\%$）。

2. **二维强放热可压缩 $\mathrm{CH_4}$–空气层流同轴扩散火焰（`ch4_laminar_flame`）**
   - **算例描述**：与上例同构的二维同轴扩散流道，燃料入口 $Y_{\mathrm{CH_4}}=0.25, Y_{\mathrm{N_2}}=0.75$、空气入口 $Y_{\mathrm{O_2}}=0.233, Y_{\mathrm{N_2}}=0.767$，入口温度 $500\ \mathrm{K}$、速度 $0.25\ \mathrm{m/s}$，采用单步有限速率甲烷氧化机理（$A=5\times10^7, E_a=70\ \mathrm{kJ/mol}$）与完整可压缩理想气体状态方程。
   - **结果与分析**：如图5.22所示，强放热反应在化学计量混合面形成高温扩散火焰锋（$T_{\max}=1603.7\ \mathrm{K}$），高温引起气体密度剧烈下降 $3.41$ 倍，连续性约束驱动热膨胀流场加速 $2.73$ 倍（$U_{\max}=0.682\ \mathrm{m/s}$），全过程温度—混合分数散点严格受 Bilger 平衡片包络约束，单元质量不平衡为 $6.93\times10^{-18}$。

![二维强放热可压缩 CH4-空气层流同轴扩散火焰云图](../validation/figures/reacting_ch4_laminar_contour.svg)

**图5.22** 二维可压缩强放热 $\mathrm{CH_4}$–空气层流同轴扩散火焰温度、密度与速度场云图（$T_{\max}=1603.7\ \mathrm{K}$，热膨胀加速 $2.73$ 倍）。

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
   - **结果与分析**：如图5.24—5.25所示，高速引燃流与冷主气流的剪切层中产生强湍流脉动，激发斜向扩展的湍流预混火焰锋面（火焰厚度向下游横向扩展至 $35\text{–}42\ \mathrm{mm}$）。强放热膨胀使下游最大轴向速度由惰性工况的 $132.19\ \mathrm{m/s}$ 显著加速至 $158.51\ \mathrm{m/s}$（$k$–$\varepsilon$+EDM，$T_{\max}=2138.7\ \mathrm{K}$）、$151.63\ \mathrm{m/s}$（SST+EDM，$T_{\max}=2069.6\ \mathrm{K}$）和 $146.71\ \mathrm{m/s}$（$k$–$\varepsilon$+FR/ED，$T_{\max}=2108.3\ \mathrm{K}$）。对比纯 EDM 与 FR/ED 可清晰看到湍流—化学耦合差异：纯 EDM 只要存在反应物与产物就会立即以 $\varepsilon/k$ 速率放热，导致引燃剪切层上游温度抬升偏早；而 FR/ED 在冷侧受 Arrhenius 活化能限制，正确再现了实验观测到的上游点火延迟与较缓的初期火焰张角。

![Moreau (1977) 湍流预混燃烧室流场云图（可压缩 k-epsilon + EDM）](../validation/figures/reacting_moreau_contour.svg)

**图5.24** Moreau (1977) 二维湍流预混燃烧室可压缩 $k$–$\varepsilon$ + EDM 燃烧云图，清晰呈现高温引燃流下游斜向扩展的湍流火焰锋面与热膨胀加速。

![Moreau (1977) 湍流预混燃烧室不同湍流与燃烧模型截面温度与速度对比](../validation/figures/reacting_moreau_profiles.svg)

**图5.25** Moreau (1977) 燃烧室下游截面温度与速度分布对比（惰性流动、$k$–$\varepsilon$+EDM、SST+EDM 与 $k$–$\varepsilon$+FR/ED，FR/ED 准确体现冷侧化学动力学点火延迟）。

2. **二维平面湍流非预混 $\mathrm{CH_4}$–空气同轴射流扩散火焰（`turbulent_jet_keps_edm` 与 `turbulent_jet_keps_edc`）**
   - **算例描述**：冷态燃料射流（$U=24\ \mathrm{m/s}, T=300\ \mathrm{K}, Y_{\mathrm{CH_4}}=0.25, Y_{\mathrm{N_2}}=0.75, I=8\%$）与外侧同向冷空气（$U=12\ \mathrm{m/s}, T=300\ \mathrm{K}, Y_{\mathrm{O_2}}=0.233, I=5\%$）形成湍流剪切扩散火焰，采用变密度可压缩 $k$–$\varepsilon$ 分别耦合纯混合控制的 EDM（式 5.157）与包含精细结构恒压 ODE 积分的 EDC（式 5.159—5.160，配 `venkatakrishnan` 光滑限制器消除小浓度下冲）。
   - **结果与分析**：如图5.26所示，两种模型均在 $3844\text{–}3993$ 步内稳定收敛至机器级守恒（$\max|\sum y_k-1|=0$、质量不平衡 $\le 1.42\times10^{-16}$），峰值速度因热膨胀由 $24\ \mathrm{m/s}$ 加速至 $41.70\ \mathrm{m/s}$（EDM）与 $45.65\ \mathrm{m/s}$（EDC，反应区更集中、放热更强）。EDM 预测峰值温度 $1685.2\ \mathrm{K}$，而 EDC 通过精细尺度反应区时间 $\tau^*$ 内的有限速率 ODE 积分给出更集中的反应区与更高峰值温度 $1909.8\ \mathrm{K}$——两者均严格位于该进气组分对应的绝热化学平衡片峰值 $T_{\mathrm{eq}}(Z_{\mathrm{st}})=2059.2\ \mathrm{K}$ 之下，直观展现了 $Da\sim 1$ 条件下精细结构动力学与湍流混合的共同调控作用。

![二维湍流非预混 CH4–空气射流火焰 EDM 与 EDC 云图对比](../validation/figures/reacting_turbulent_jet_contour.svg)

**图5.26** 二维平面湍流非预混 $\mathrm{CH_4}$–空气射流扩散火焰 EDM 与 EDC 模型温度场云图对比（峰值温度 $1685.2\ \mathrm{K}$ 与 $1909.8\ \mathrm{K}$ 均严格受绝热化学平衡片 $T_{\mathrm{eq}}(Z_{\mathrm{st}})=2059.2\ \mathrm{K}$ 约束）。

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
| `ms_nozzle` / `enthalpy_diffusion`（2） | 第3.11.9节（图5.18—5.19） | 三元可压缩等熵流与不等比热焓扩散项 | 喷管 $p\ L_2=0.926\%$；焓扩散温偏 $-29.35\ \mathrm{K}$，$T\ L_2=4.14\times10^{-5}$ |
| `reversible_*` / `ignition_wd1_*` / `ignition_wd2`（6） | 第3.12.3节（图5.20） | 可逆基元平衡、总焓/显焓等价性与刚性自燃 ODE | BDF2 误差降至 $9.58\times10^{-7}$；自燃误差 $\le 5.85\times10^{-5}$；总/显焓差 $1.28\times10^{-7}$ |
| `burke_schumann` / `ch4_laminar_flame` / `premixed_1d`（3） | 第3.12.4节（图5.21—5.23） | 平面层流扩散火焰、强放热膨胀与一维预混火焰 | $Z\ L_2=0.817\%$；$\mathrm{CH_4}$ 热膨胀加速 $2.73\times$；预混燃温误差 $1.22\%$ |
| `moreau_*` / `turbulent_jet_*`（6） | 第3.12.7节（图5.24—5.26） | 湍流预混（EDM/SST/FR-ED）与非预混射流（EDM/EDC） | Moreau 火焰展宽 $35\text{–}42\ \mathrm{mm}$；射流 EDM $1685.2\ \mathrm{K}$ / EDC $1909.8\ \mathrm{K}$ |

需要指出的是，当前模型采用常值或线性 $c_{p,k}(T)$、混合物平均 Fick 扩散与二维 RANS 压力基可压缩 SIMPLE 框架，尚未包含 7 系数 NASA 热力学多项式、热辐射、完整 Maxwell–Stefan 扩散或适用于强激波/爆轰（DDT）的密度基激波捕捉格式；在高温单步总包机理下由于缺少自由基离解，绝热火焰温度高于真实详细机理值，使用时应遵循第3.12.8节所述的适用边界。

### 3.12.11 化学源项的离散与精细结构积分

`ChemistryModel` 为每个单元计算各组分的生成速率 $\dot\omega_k^+$、消耗系数 $d_k$，并给出线性化形式 $\dot\omega_k\approx S_k-d_k\,y_k$（$S_k,d_k\ge0$）。送入第 3.11 节的组分输运方程时 $S_k$ 进入右端，$d_k$ 进入对角，使系数矩阵保持对角占优。

**1. Arrhenius 有限速率。**对每个反应 $j$，正向速率

$$
q_{f,j}=A_jT^{\beta_j}\mathrm e^{-E_j/RT}\,\Big(\sum_k\eta_{k}\,[X_k]\Big)\ \prod_{k\in\text{反应物}}[X_k]^{n_{kj}},\qquad [X_k]=\frac{\rho y_k}{M_k},
$$

三体项 $\sum\eta_k[X_k]$ 只在三体反应中出现；可逆反应还有反向速率 $q_{r,j}$（对产物浓度同样处理）。组分 $k$ 的生成和消耗按化学计量系数累计到 $\dot\omega_k^{+}$ 与 $\dot\omega_k^{-}$。消耗项的对角系数取

$$
d_k=\max\Big(\frac{\dot\omega_k^-}{y_k},\ \sum_j\max(1,n_{kj})\frac{q_jM_k\nu_{kj}}{y_k},\ \frac{\dot\omega_k^+}{0.1}\Big),\quad
S_k=\max\big(0,\ \dot\omega_k^+-\dot\omega_k^-+d_ky_k\big)
$$

（$y_k<10^{-15}$ 时前两项为 0）。第一项保证消耗按线性化的“反应物越少消耗越慢”；第二项取负偏导数使迭代更稳定；第三项 $\dot\omega_k^+/0.1$ 是**生成物过冲保护**：快速反应中生成速率很大时，该对角项使单次外迭代内生成组分的质量分数增量大致不超过 $0.1$；因为 $S_k-d_ky_k=\dot\omega_k$ 恒成立，它只改变迭代路径而不改变收敛后的解。`minimum_reaction_temperature` 以下反应关闭，`chemistry_relaxation` 可对 $S_k$、$d_k$ 亚松弛。

**2. 涡耗散模型（EDM）。**

$$
R_j=A_{\rm EDM}\,\rho\,\omega_{\rm mix}\,\min\!\Big(\min_{k\in\text{反应物}}\frac{y_k}{\nu_{kj}M_k},\ B_{\rm EDM}\frac{\sum_{k\in\text{产物}}y_k}{\sum_{k\in\text{产物}}\nu_{kj}M_k}\Big),
$$

混合频率 $\omega_{\rm mix}=\varepsilon/k$（$k$–$\varepsilon$）或 $\beta^*\omega$（SST，见 `TurbulenceModel::mixingRate`）。`edm_A`、`edm_B` 为 $A_{\rm EDM}$、$B_{\rm EDM}$（可按反应单独指定，缺省 $4.0$ 与 $0.5$）；$B_{\rm EDM}\le0$ 时去掉产物项。**有限速率/涡耗散联合（`finite_rate_edm`）**取 $R_j=\min(q_{f,j}-q_{r,j},\ R_j^{\rm EDM})$（净速率为负时对产物取同样的限制）。

**3. 涡耗散概念（EDC）与部分搅拌反应器（PaSR）。**两者都把每个单元看成“精细结构（反应）”与“周围流体”两部分，源项写成

$$
\dot\omega_k=\frac{\rho\,\kappa}{\tau^*}\,(y_k^*-y_k),
$$

其中 $y_k^*$ 是初始为 $y_k$ 的**等压（或定容）绝热反应器**在停留时间 $\tau^*$ 后的组成。对 EDC：

$$
\xi^*=\min\!\Big(C_\xi\Big(\frac{\nu\varepsilon}{k^2}\Big)^{1/4},\,0.99\Big),\quad
\kappa=\min\!\Big(\frac{\xi^{*2}}{1-\xi^{*2}},1\Big),\quad
\tau^*=C_\tau\sqrt{\nu/\varepsilon},
$$

$C_\xi=2.1377$、$C_\tau=0.4082$（`edc_c_xi`、`edc_c_tau`）。对 PaSR：$\tau_{\rm mix}=C_{\rm mix}k/\varepsilon$，化学时间 $\tau_c=\big[\max_k\dot\omega_k^-/(\rho y_k)\big]^{-1}$，

$$
\kappa=\frac{\tau_c}{\tau_c+\tau_{\rm mix}},\qquad \tau^*=\min(\tau_c,\tau_{\rm mix}),\qquad C_{\rm mix}=\texttt{pasr\_c\_mix}.
$$

此时 $S_k=\rho\kappa y_k^*/\tau^*$，$d_k=\rho\kappa/\tau^*$，线性化不动点即 $y_k=y_k^*$。

**4. 精细结构的 ODE 积分。**$y_k^*$ 由自适应子步的显式二阶中点（RK2）法积分

$$
\frac{\mathrm dy_k}{\mathrm dt}=\frac{\dot\omega_k(\mathbf y,T,\rho)}{\rho},\qquad
h-\tfrac{p}{\rho}=\text{常数（定压，温度由焓反求）或 }e=\text{常数（定容）}.
$$

子步长 $\Delta t_s$ 取 $\min\big(\tau^*-t,\ 0.1/\max_k(|\dot y_k|/\max(y_k,10^{-3})),\ 20/|\dot T|\big)$（定压；定容分别取 $0.01$ 与 $1$），并在子步内检查**正定性**：若半步后某组分会为负，缩小子步（最多 6 次尝试，缩小系数不小于 $10^{-4}$）；每步末对质量分数归一化使 $\sum y_k=1$。每个子步根据组成重新求解温度（定压：由总焓反求；定容：由内能牛顿迭代，上限 15 次），所以反应热通过温度反馈进入速率，从而能捕捉点火时的热失控。最大子步数 400（定容 20000）。

**5. 瞬态强刚性问题的算子分裂。**`chemistry_ode = true` 时，每个流场时间步开始处对所有单元以 $\Delta t$ 为停留时间积分一次化学反应（定压或 `chemistry_ode_mode = constant_volume` 的定容模式），把净速率 $\rho(y_k^{\rm new}-y_k^{\rm old})/\Delta t$ 作为常源项（$d_k=0$）送入组分方程。适合零维自燃等化学时间远小于流场时间步的问题；代价是对流—化学的耦合只有一阶（Lie 分裂）精度。

**6. 守恒检查。**每次评估后检查 $\sum_k\dot\omega_k=0$（质量）及总放热 $\sum_k(-h_{f,k}^0)\dot\omega_k$，读入机理时自动验证每个反应的化学计量质量守恒 $\sum_k(\nu''_{kj}-\nu'_{kj})M_k=0$。

## 本章小结

多组分流动以共享混合物速度和扩散通量为基础。组分方程必须满足质量分数归一、扩散通量总和为零和元素守恒。可压缩多组分能量方程还需包含组分扩散携带的焓及生成焓对应的化学能源；总焓格式（无独立 $S_{chem}$）与显焓格式（含 $S_{chem}=-\sum_k h_{f,k}^0\dot\omega_k$）在热力学和离散层面必须严格成套一致。

化学反应源项可由总包或基元机理、Arrhenius 定律和多步反应网络计算。有限速率模型保留化学动力学，EDM 以湍流混合控制快速反应，FR/ED 与 EDC/PaSR 则通过动力学—混合最小速率或局部精细结构反应器处理有限 Damköhler 数效应。通过结合 Patankar 保正线性化、过冲保护和刚性 ODE 算子分裂，本项目已在压力基可压缩 SIMPLE 求解器中完成多组分可压缩流动、变物性 RANS 湍流与层流/湍流燃烧模型的耦合实现，并通过了 17 组解析、ODE/BVP 及经典文献算例验证。DDT 还涉及强激波和反应区耦合，需要高分辨率可压缩算法和 AMR，不能简单套用亚声速 SIMPLE 框架。

## 习题

1. 对所有组分方程求和，证明 $\sum_k\mathbf j_k=0$ 和 $\sum_k\dot\omega_k=0$ 的必要性。
2. 推导理想气体混合物的 $R_{mix}=R_u\sum_ky_k/M_k$，并说明质量分数和摩尔分数如何转换。
3. 解释多组分总焓方程中 $-\nabla\cdot\sum_kh_k\mathbf j_k$ 的物理意义。
4. 对反应 $\mathrm F+a\mathrm{Ox}\rightarrow b\mathrm{Pr}$，验证各组分的质量生成率满足总质量守恒，并写出相应元素守恒条件。
5. 为什么 Arrhenius 源项不能直接对平均温度求值后就代表湍流平均反应速率？
6. 比较有限速率、EDM 和 EDC 对化学时间尺度与湍流时间尺度的处理。
7. 分析 $Da\gg1$、$Da\sim1$ 和 $Da\ll1$ 时数值求解中应重点关注的误差来源。
8. 说明强爆轰计算为什么需要高分辨率守恒格式和 AMR，以及仅加密网格为何仍不足以保证正确起爆。

## 延伸阅读

1. Bird, R. B., Stewart, W. E., and Lightfoot, E. N. *Transport Phenomena*. 2nd ed., Wiley, 2002.
2. Kee, R. J., Coltrin, M. E., and Glarborg, P. *Chemically Reacting Flow: Theory and Practice*. Wiley, 2003.
3. Poinsot, T., and Veynante, D. *Theoretical and Numerical Combustion*. 3rd ed., 2011.
4. Peters, N. *Turbulent Combustion*. Cambridge University Press, 2000.
5. Wilke, C. R. A viscosity equation for gas mixtures. *Journal of Chemical Physics*, 1950, 18: 517–519. [DOI: 10.1063/1.1747673](https://doi.org/10.1063/1.1747673).
6. Taylor, R., and Krishna, R. *Multicomponent Mass Transfer*. Wiley, 1993.
7. Duncan, J. B., and Toor, H. L. An experimental study of three component gas diffusion. *AIChE Journal*, 1962, 8: 38–41. [NASA ADS record](https://ui.adsabs.harvard.edu/abs/1962AIChE...8...38D/abstract).
8. Crank, J. *The Mathematics of Diffusion*. 2nd ed., Oxford University Press, 1975.
9. Krishna, R., and Wesselingh, J. A. The Maxwell–Stefan approach to mass transfer. *Chemical Engineering Science*, 1997, 52: 861–911.
10. [COMSOL Application Library: Stefan Tube](https://doc.comsol.com/6.1/doc/com.comsol.help.models.chem.stefan_tube/stefan_tube.html). 包含三元 Stefan 管的模型方程、二元扩散系数和实验对比设置。
11. Burke, S. P., and Schumann, T. E. W. Diffusion flames. *Industrial & Engineering Chemistry*, 1928, 20(10): 998–1004.
12. Magnussen, B. F., and Hjertager, B. H. On mathematical modeling of turbulent combustion with special emphasis on soot formation and combustion. *Symposium (International) on Combustion*, 1977, 16(1): 719–729.
13. Moreau, P. Turbulent flame development in a high velocity premixed flow. *AIAA Paper* 77-49, 1977.
14. Westbrook, C. K., and Dryer, F. L. Simplified reaction mechanisms for the oxidation of hydrocarbon fuels in flames. *Combustion Science and Technology*, 1981, 27(1–2): 31–43.
15. Magnussen, B. F. On the structure of turbulence and a generalized eddy dissipation concept for chemical reaction in turbulent flow. *AIAA Paper* 81-0042, 1981.
