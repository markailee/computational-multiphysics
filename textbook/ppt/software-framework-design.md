---
marp: true
theme: default
size: 16:9
paginate: true
footer: 计算多物理场 · 程序框架设计：分层结构、核心抽象、耦合机制与改进建议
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
td code,th code{overflow-wrap:anywhere}.nf td:first-child,.nf th:first-child{white-space:nowrap}.na td code,.na th code{overflow-wrap:normal}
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

# 多物理场求解程序的框架设计

## 分层结构 · 核心抽象 · 耦合机制 · 评估与改进建议

以 `src/`（约 1.9 万行 C++17）为对象，按“**网格 → 离散算子 → 物理求解器 → 耦合层**”的顺序，说明每个类为什么这样设计、对应教材哪一章，最后给出**有代码证据**的改进建议。

<div class="foot">对应教材：第1–9章（重点第2、7、8、9章）；代码状态：当前工作区（基于提交 20a3c7d，含未提交的中子学修改）</div>

---

## 本讲路线

| 部分 | 内容 | 回答的问题 |
|---|---|---|
| **一、总览** | 目标、源码地图、分层图、设计原则 | 程序由哪些部分构成，依赖方向是什么 |
| **二、基础层** | `mesh/` `fvm/` `material/` | 一个标量方程是怎样被装配、求解的 |
| **三、物理求解器** | 流动、固体导热、结构、声学、中子 | 五个求解器共享什么、各自特殊在哪 |
| **四、耦合层** | `CoupledSolver` `InterfaceMapper` | 8 种耦合如何交换数据并保证守恒 |
| **五、评估** | 验证体系、优点、问题清单 | 这个框架的真实状况如何 |
| **六、改进建议** | 7 项建议、迁移路线、扩展清单 | 下一步怎么改，先改什么 |

<div class="box small">

阅读建议：先看**第 3 节分层图**和**第 24 节耦合骨架**（标题序号），它们是全讲的两条主线；第六部分的每条建议都标明了依据的代码位置，可以直接对照。

</div>

---

<!-- _class: divider -->
<!-- _paginate: false -->

# 一、总览

## 目标 · 源码地图 · 分层结构 · 设计原则

---

## 1. 设计目标：把“方程—离散—算法—代码—验证”做成一条可运行的链

<div class="c55">
<div>

- **教学可读**：owner/neighbour 连通性显式存储，每个算子函数对应教材中的一个公式
- **守恒可查**：每个内部面只存一个通量，两侧取相反号；诊断量直接给出单元残量与全局收支
- **可复用**：同一套 FVM 基础层服务流动、传热、组分、湍流、固体导热
- **可验证**：每个求解器都配有解析解/基准算例，指标写入 CSV
- **可耦合**：求解器保存/回滚状态，并提供界面读写函数，由耦合层驱动

</div>
<div>

| 项目 | 规模 |
|---|---:|
| C++17 源文件（`src/`） | 65 个 |
| 代码行数（`.cpp/.hpp`） | 19 448 |
| 物理求解器 | 5 个 |
| 耦合模式 | 8 种 |
| 算例目录（`cases/`） | 约 80 个 |
| Python 生成/验证脚本 | 29 个 |
| 指标 CSV / 指标行 | 22 个 / 约 234 行 |

</div>
</div>

<div class="foot">统计方法：对 <code>src/</code> 下 <code>.cpp/.hpp</code> 做 <code>wc -l</code>；指标行为 <code>validation/*_metrics.csv</code> 去表头后的行数之和。</div>

---

## 2. 源码地图与教材对应

<!-- _class: small -->

| 目录 | 行数 | 主要类型 | 对应教材 |
|---|---:|---|---|
| `mesh/` | 632 | `Mesh` `Cell` `Face` `BoundaryPatch` `readGmsh` `Vector2` | 第2章 §2.3 |
| `fvm/` | 1 235 | `Field<T>` `GradientScheme` `Operators` `ScalarTransport` `TimeDerivative` `PetscLinearSystem` `Config` | 第2章 §2.4–2.10 |
| `material/` | 599 | `MaterialModel` 及 3 个实现 | §3.7、§3.11 |
| `flow/` | 6 347 | `SimpleSolver` `EnergyModel` `TurbulenceModel` `MultiSpeciesModel` `ChemistryModel` `multiphase/` | 第3章 |
| `heat/` | 532 | `SolidHeatSolver` | §2.12.5、第7章 |
| `elastic/` | 1 647 | `ElasticSolver`（中位对偶 FVM / C⁰ 有限元） | 第4章 |
| `acoustic/` | 1 603 | `AcousticSolver`（同上，含平均流） | 第5章 |
| `neutron/` | 4 270 | `NeutronSolver`（$S_N$、扩散、本征值、动力学） | 第6章 |
| `coupling/` | 2 519 | `CoupledSolver` `InterfaceMapper` `AitkenRelaxation` | 第7–9章 |
| `main.cpp` | 64 | PETSc 生命周期、按 `physics` 分派 | — |

<div class="foot"><code>flow/</code> 与 <code>neutron/</code> 合计占 55%：模块最多、选项最多，也是后文“模块接口”问题的集中区。</div>

---

## 3. 分层架构：依赖只向下，五个物理求解器互不包含

![h:440 分层架构图](assets/framework-layers.svg)

<div class="box small">

`flow/heat/acoustic/elastic/neutron` 的 `#include` 只指向 `fvm/ mesh/ material/` 和自己的目录；**只有 `coupling/` 同时包含它们**。因此单场程序可以单独验证，耦合层是唯一的“横向”代码。

</div>

---

## 4. 五条设计原则及其在代码中的落点

<!-- _class: small -->

| 原则 | 代码落点 | 教材 |
|---|---|---|
| **守恒优先** | `Face.owner / neighbour`；`Cell.faceSigns = ±1`：一个内部面只有一个通量，两侧相反号累加 | §2.4 |
| **连通性显式** | `Cell.nodes / faces`、`BoundaryPatch.faces`；面排序为“内部面在前、边界面在后” | §2.3 |
| **算子复用** | `ScalarTransportEquation` + `solveScalarTransport`：能量、$k$、$\varepsilon$、$\omega$、组分、固体导热共用一个装配器 | §2.5–2.8 |
| **配置驱动 + 组合** | `case.in` 的键决定创建哪些模块；`std::unique_ptr<EnergyModel>` 等成员为空即不启用；工厂函数 `makeXxxModel(config)` | §2.11 |
| **双入口** | `run()`：独立运行、写文件；`saveState / restoreState / advanceCoupledStep`：无 IO、可回滚，给耦合层用 | §7.3、§8.2.2 |

<div class="warm small">

虚接口只用在四处：`PhysicsSolver`、`MaterialModel`、`GradientScheme`、`MultiphaseModel`。其余模块（能量、湍流、组分……）靠“约定同名方法”而非公共基类——这是后文问题 5 的来源。

</div>

---

<!-- _class: divider -->
<!-- _paginate: false -->

# 二、基础层

## `mesh/` · `fvm/` · `material/`

---

## 5. 网格数据结构：把 owner–neighbour 约定写成字段

<div class="c55">
<div>

```cpp
struct Cell {
  std::vector<int> nodes;      // 逆时针
  std::vector<int> faces;      // 面编号
  std::vector<int> faceSigns;  // +1 owner / -1 neighbour
  Vector2 centre;  double volume;
};
struct Face {
  int node0, node1;
  int owner, neighbour = -1;   // <0 即边界面
  int patch;
  Vector2 centre, normal;      // 法向指出 owner
  double area, delta, ownerWeight;
};
```

</div>
<div>

- `faceSigns` 让单元循环写成 $\sum_f s_f F_f$，**同一个通量在两侧自动相反**
- $\delta=\mathbf n\cdot(\mathbf x_N-\mathbf x_P)$，边界面取 $\mathbf n\cdot(\mathbf x_f-\mathbf x_P)$，扩散导纳为 $\Gamma A/\delta$
- $w_P=d_N/(d_P+d_N)$，面值 $\phi_f=w_P\phi_P+(1-w_P)\phi_N$
- 二维：面是线段，`area` 是边长，`volume` 是面积；`Vector2` 贯穿所有模块

</div>
</div>

<div class="foot">教材 §2.3.2（单元与面的几何量）、§2.4（有限体积积分）。</div>

---

## 6. 网格如何建立：`Mesh::buildGeometry` 的七步

1. **读取**：`readGmsh` 解析 ASCII 2.2/4.1 的节点、三角形/四边形、**带物理名的线单元**（→ patch）
2. **定向**：节点按有向面积 $<0$ 翻转为逆时针；$V=\tfrac12\sum_i(x_iy_{i+1}-x_{i+1}y_i)$，同时得形心
3. **造面**：每条边用 `EdgeKey(min,max)` 去重；首次出现建面并设 owner，再次出现设 neighbour，**第三次出现报错**
4. **重排**：`stable_sort` 把内部面放前、边界面放后 → 内部面循环 $[0,N_i)$，边界面循环 $[N_i,N_f)$
5. **面几何**：$\mathbf n=(\Delta y,-\Delta x)/|\Delta\mathbf x|$，`delta`，`ownerWeight`
6. **分 patch**：边界面按节点对匹配 Gmsh 线单元，找不到即报错
7. **体检**：`delta ≤ 10⁻¹²√V` 视为非凸/翻转单元，直接抛异常

<div class="box small">

ALE 时调用 `recomputeGeometry()`：**只重算几何、不动拓扑**（owner/neighbour/面顺序不变），这是流场数组在动网格下继续有效的前提。

</div>

---

## 7. 场与边界值：`Field<T>` 的三块存储

<div class="c55">
<div>

```cpp
template <typename Value> class Field {
  std::vector<Value> values_;     // 单元中心值
  std::vector<Value> boundary_;   // 每个面一个槽，
                                  // 仅边界面使用
  std::vector<char>  boundaryDirichlet_;
};
using ScalarField = Field<double>;
using VectorField = Field<Vector2>;
```

通用算子只看 `boundary()` 与 `boundaryDirichlet()`，**不知道**“入口”“壁面”“阻抗”等物理含义。

</div>
<div>

边界条件由各物理自己解析 `[boundary.<patch>]`：

| 解析位置 | 物理 |
|---|---|
| `FlowBoundaryConditions` | 速度、压力、总压 |
| `EnergyModel::readBoundary` | 温度、热流、总温 |
| `TurbulenceModel::readBoundary` | $k,\varepsilon,\omega$ |
| `SolidHeatSolver::readBoundary` | 固体温度、对流 |
| `ElasticBoundaryConditions` | 位移、牵引力 |
| `AcousticBoundaryConditions` | 刚壁、阻抗、吸收 |
| `NeutronSolver::buildBoundaries` | 真空、反射、Marshak… |

</div>
</div>

<div class="foot">七套解析各自独立：好处是物理边界语义局部化；代价见“问题清单”。教材 §2.9。</div>

---

## 8. 梯度重构：策略模式 + 工厂

<div class="c55">
<div>

```cpp
class GradientScheme {            // 抽象策略
 public:
  virtual std::vector<ScalarGradient>
      scalar(const ScalarField&) const = 0;
  virtual std::vector<VectorGradient>
      vector(const VectorField&) const = 0;
};
class GaussGradient final;        // Green–Gauss + 修正扫描
class LeastSquaresGradient final; // 加权最小二乘（默认）
enum class GradientLimiter
  { None, BarthJespersen, Venkatakrishnan };
std::unique_ptr<GradientScheme>
  makeGradientScheme(const std::string& name);
```

</div>
<div>

| 用途 | 梯度 | 限制器 |
|---|---|---|
| 非正交扩散修正 | 原始梯度 | 否 |
| 二阶迎风对流重构 | 限制后梯度 | 可选 |
| Rhie–Chow、压力修正 | 原始梯度 | 否 |

- 标量梯度是 `Vector2`，向量梯度是 `std::array<Vector2,2>`；实现用模板 `Gradient<Value>` 统一
- 限制器按**分量**独立计算系数 $\in[0,1]$，保证面重构值落在邻域极值之间
- 选择写在 `case.in`：`gradient = least_squares`、`gradient_limiter = barth_jespersen`

</div>
</div>

<div class="foot">教材 §2.6（高阶对流与梯度重构）。</div>

---

## 9. 面算子：扩散与对流逐项对应教材公式

<!-- _class: small -->

| 数学项 | 函数/位置 | 实现要点 |
|---|---|---|
| 面扩散系数 $\Gamma_f=\bigl[\tfrac{1-w}{\Gamma_P}+\tfrac{w}{\Gamma_N}\bigr]^{-1}$ | `ScalarTransport`（`harmonicDiffusivity`） | 材料跳变（固体导热、中子扩散）用调和平均，否则线性插值 |
| 隐式扩散 $D_f=\Gamma_fA_f/\delta_f$ | `diffusionConductance` | 过松弛分解的**正交部分**，进矩阵 |
| 非正交修正 $\mathbf k_f=\mathbf S_f-\tfrac{A_f}{\delta_f}\mathbf d_{PN}$ | `nonOrthogonalVector` | 显式：`rhs += Γ_f k·∇φ_f`，用上一轮梯度 |
| 一阶迎风 $\dot m_f\phi_f$ | `upwindConvection(ṁ)` → 4 个系数 | 进矩阵，保证对角占优 |
| 二阶迎风延迟修正 $\dot m_f(\phi^{SOU}_f-\phi^{UW}_f)$ | `secondOrderUpwindFaceValue` | 显式，限制后梯度重构 |
| Rhie–Chow 系数 $\rho\,\overline{V/a_P}\,A_f/\delta_f$ | `rhieChowCoefficient` | 用**松弛后的**动量对角系数 |

<div class="box small">

“**隐式取稳定、显式补精度**”是整个 `fvm/` 层的统一做法：矩阵永远是 M 矩阵，高阶与非正交部分放右端并随外迭代收敛。对应教材 §2.5.3、§2.6.3。

</div>

---

## 10. `ScalarTransportEquation`：把一个标量方程描述成一组引用

<!-- _class: tiny -->

| 字段 | 对应数学项 | 谁来设置 |
|---|---|---|
| `field` / `previous` / `old` / `oldOld` | $\phi^{k+1},\ \phi^{k},\ \phi^{n},\ \phi^{n-1}$ | 各求解器 |
| `massFlux` | $\dot m_f$（固体导热全为 0） | 流动求解器 |
| `diffusivity` + `harmonicDiffusivity` | $\Gamma$、面插值方式 | 能量/组分/湍流/固体 |
| `source` / `destruction` | $S_c$、$S_p$（`diag += V·destruction`，Patankar 线性化） | 各模型 |
| `constrainedCells` / `constrainedValues` | 壁面函数或固定值单元（行置 1） | 湍流 |
| `time` (`TimeCoefficients`) | $c_0,c_1,c_2$（Euler/BDF2） | `TimeDerivative` |
| `densityField` / `old*DensityField` | 可压缩 $\rho V$ 历史项 | 流动求解器 |
| `oldVolumeField` / `oldOldVolumeField` | ALE 的 $V^n,V^{n-1}$ | 流动求解器 |
| `robinCoefficient` / `robinAmbient` | 隐式 Robin：$-\Gamma\partial_n\phi=h(\phi-\phi_\infty)$ | 能量/固体 |
| `additionalFaceFlux` | 显式附加面通量 | 组分/能量 |
| `relaxation`、线性求解选项、限制器 | 隐式欠松弛 $\alpha$、KSP/PC | 各求解器 |

<div class="foot">调用者（<code>solveScalarTransport</code>）：<code>EnergyModel</code>、<code>MultiSpeciesModel</code>、<code>TurbulenceModel</code>、<code>SolidHeatSolver</code>。</div>

---

## 11. `solveScalarTransport` 的装配顺序

<div class="c55">
<div>

1. **单元循环**：时间项 $\rho V c_0$ 进对角，历史项和源项进右端
2. **内部面**：调和/线性 $\Gamma_f$ → 隐式扩散；非正交修正；迎风系数；二阶延迟修正；附加面通量
3. **边界面**：Robin 隐式消元 / Dirichlet 扩散导纳 / 出流迎风与延迟修正
4. **连续性残量**：$\Delta_P=c_0\rho V-\ldots+\sum s_f\dot m_f$；$\Delta_P<0$ 进对角，$>0$ 进右端（保持对角占优）
5. **约束单元**：固定值行置 1，并把列贡献移到其他行右端
6. **隐式欠松弛**：$a_P\!\leftarrow a_P/\alpha$，$b\!\leftarrow b+\tfrac{1-\alpha}{\alpha}a_P\phi^k$
7. **求解**：`setMatrix` → `PetscLinearSystem::solve`

</div>
<div>

方程形式（教材 §2.8 的单元代数方程）：

$$
a_P\phi_P+\sum_N a_N\phi_N=b_P
$$

其中
$$
a_P=\sum_N(-a_N)+\underbrace{c_0\rho V}_{\text{时间}}+\underbrace{V S_p}_{\text{汇}}+\ldots
$$

<div class="box small">

能量、湍流（$k$、$\varepsilon/\omega$）、组分、固体导热走**同一份**这段代码；区别只在 `massFlux`、`diffusivity` 与源项由谁提供。**动量与压力修正方程不在其中**：它们在 `SimpleSolver::solveMomentum / correctPressure` 中单独装配（需保留 $a_P$ 供 Rhie–Chow、含湍流应力项）。

</div>

</div>
</div>

---

## 12. 时间离散与线性求解

<div class="columns">
<div>

### `TimeDerivative`

```cpp
TimeCoefficients coefficients(double dt, bool hasOldOld) const {
  if (steady)  return {};
  if (euler || !hasOldOld)  return {1/dt, 1/dt, 0};
  return {1.5/dt, 2/dt, -0.5/dt};     // BDF2
}
```

- 对角 `+= ρ V c₀`，右端 `+= ρ V (c₁φⁿ + c₂φⁿ⁻¹)`
- BDF2 的**第一步自动退化为 Euler**（尚无 $\phi^{n-1}$）
- 求解器各自保存 `old / oldOld` 并在 `updateTimeHistory()` 中平移

</div>
<div>

### `SparseMatrix` → `PetscLinearSystem`

1. 装配到 `SparseMatrix`（行存 `std::map<int,double>`）
2. `setMatrix`：`MatZeroEntries` 后逐行 `MatSetValues` 进 `MATSEQAIJ`
3. 每次求解设置 `KSPType / PCType`（默认 `bcgs+ilu`；弹性有限元 `cg+icc`；中子 `gmres+ilu`），`KSPSetFromOptions` 允许命令行覆盖
4. `KSPSolve`；收敛原因 $<0$ 抛异常
5. 每个方程拥有**常驻**的 `Mat/Vec/KSP`（`momentumSystem_`、`pressureSystem_`、`energySystem_` …）

<div class="foot">仅串行：<code>PETSC_COMM_SELF</code> + <code>MATSEQAIJ</code>；<code>main</code> 在 MPI 进程数 ≠ 1 时直接报错。</div>

</div>
</div>

---

## 13. 配置与算例组织

<div class="c55">
<div>

`cases/cavity/case.in`

```ini
mesh = mesh/cavity.msh
time_scheme = steady
density = 1.0
viscosity = 0.01
gradient = least_squares
velocity_relaxation = 0.7
pressure_relaxation = 0.3

[boundary.top]
velocity = fixedValue 1 0
pressure = zeroGradient
[boundary.walls]
velocity = noSlip
```

耦合算例 `case.in`

```ini
physics = coupled
coupling_type = flow_heat
flow_case = flow_match.in
solid_heat_case = solid_match.in
flow_interface_patch = interface
```

</div>
<div>

`main.cpp` 的分派（精简）：

```cpp
Config config(caseFile);
physics = lowercase(config.get("physics","flow"));
if (physics == "coupled")  CoupledSolver(config, dir).run();
else {
  Mesh mesh = readGmsh(meshFile);
  if      (physics == "acoustic") AcousticSolver(...).run();
  else if (physics == "elastic")  ElasticSolver(...).run();
  else if (physics == "heat")     SolidHeatSolver(...).run();
  else if (physics == "neutron")  NeutronSolver(...).run();
  else if (physics == "flow")     SimpleSolver(...).run();
}
```

- `[section]` 变为前缀 `section.key`；`#` 为注释
- 取值函数带类型检查（`number / integer / boolean / vector`），坏数字抛异常
- **缺失的键静默取默认值**；多区域耦合算例通过 `flow_case = …` 引用子算例

</div>
</div>

---

## 14. 材料层：`MaterialModel` 接口与四种实现

<div class="c55">
<div>

```cpp
struct MaterialState {      // 输入
  double temperature, pressure;
  std::vector<double> massFractions, volumeFractions;
};
struct MaterialProperties { // 输出
  double density, viscosity, thermalConductivity,
         specificHeatCapacity, gasConstant;
  std::vector<double> speciesDiffusivities;
};
class MaterialModel {
  virtual MaterialProperties properties(const MaterialState&) const = 0;
  virtual double temperatureFromEnthalpy(...) const;   // 混合物 Newton 反演
  ...
};
std::unique_ptr<MaterialModel> makeMaterialModel(const Config&);
```

</div>
<div>

| `material_model` | 实现 | 要点 |
|---|---|---|
| `constant` | `ConstantMaterial` | 不可压、Boussinesq |
| `ideal_gas` | `IdealGas` | $\rho=p/(RT)$ |
| `ideal_gas_mixture` | `IdealGasMixture` | Wilke 黏度、$c_p(T)$、生成焓、混合平均扩散 |
| `volume_fraction` | `VolumeFractionMixture` | 多相物性按体积分数混合 |

- 流动求解器的 `updateMaterialProperties()` 把物性写回**逐单元数组**（`densityField_`、`viscosityField_`、`conductivityField_` …），其余模块只读数组，不直接调用材料对象
- 构造期交叉检查：Boussinesq ⇒ 必须常物性；可压缩 ⇒ 必须理想气体

</div>
</div>

<div class="foot">教材 §3.7（热膨胀与可压缩）、§3.11（多组分物性）。</div>

---

<!-- _class: divider -->
<!-- _paginate: false -->

# 三、物理求解器

## `flow/` · `heat/` · `elastic/` · `acoustic/` · `neutron/`

---

## 15. `PhysicsSolver` 契约：五个实现，五种“advance”

```cpp
class PhysicsSolver {
 public:
  virtual std::string name() const = 0;
  virtual void initialize() = 0;
  virtual void advance(double dt) = 0;
  virtual void write(const std::filesystem::path& file) const = 0;
};
```

<!-- _class: small -->

| 求解器 | 网格引用 | 未知量位置 | `advance(dt)` 实际做的事 |
|---|---|---|---|
| `SimpleSolver` | `Mesh&`（可变，ALE） | 单元 | `initialize()` + 一个 $\Delta t$ 的 SIMPLE 外迭代；未收敛抛异常 |
| `SolidHeatSolver` | `const Mesh&` | 单元 | 一个隐式时间步（须为瞬态格式） |
| `ElasticSolver` | `const Mesh&` | 节点（2 自由度） | 一个 Newmark 步，**步内即提交** |
| `AcousticSolver` | `const Mesh&` | 节点 | 一个 Newmark/中心差分步，步内提交 |
| `NeutronSolver` | `const Mesh&` | 单元（群×方向） | **忽略 `dt`**，调用 `run()` 解整个问题 |

<div class="warm small">

这份契约只覆盖“独立运行”。保存/回滚/提交、界面读写都**不在**基类里，耦合层只能直接使用具体类型——这是第 30 节接口对照表和第六部分建议 D 的出发点。

</div>

---

## 16. `SimpleSolver`：协调者 + 可选模块（组合而非继承）

<div class="c45">
<div>

```text
SimpleSolver                      1 581 行
├─ FlowBoundaryConditions
├─ GradientScheme（策略）
├─ shared_ptr<MaterialModel>
├─ PetscLinearSystem × 2
│    momentumSystem_, pressureSystem_
├─ unique_ptr<EnergyModel>
├─ unique_ptr<TurbulenceModel>
├─ unique_ptr<MultiSpeciesModel>
├─ unique_ptr<ChemistryModel>
└─ unique_ptr<MultiphaseModel>
     ├ VofModel          ├ EulerEulerModel
     ├ AlgebraicSlipModel└ DpmModel
```

</div>
<div>

| `case.in` 的键 | 创建的模块 |
|---|---|
| `flow_model = boussinesq / compressible`，或 `energy = true` | `EnergyModel` |
| `turbulence_model = k_epsilon / sst…` | `TurbulenceModel` |
| `species_model = transport` | `MultiSpeciesModel` |
| `chemistry_model = …` | `ChemistryModel` |
| `multiphase_model = vof / algebraic_slip / euler_euler / dpm` | `MultiphaseModel` |

**构造期交叉检查**（快速失败）：Boussinesq 需 $\beta>0$；可压缩稳态需定压边界；混合物需组分输运；化学反应需组分；EDC/PaSR 需湍流；体积分数物性需多相模型；ODE 分裂不可配 BDF2。

</div>
</div>

<div class="foot">教材第3章的“基本流动 → 湍流 → 传热 → 可压缩 → 多相 → 多组分 → 反应”恰好对应这一串可选模块。</div>

---

## 17. SIMPLE 外迭代：一次 `solveStep()` 中各模块的挂接点

![h:372 SIMPLE 外迭代与模块挂接点](assets/framework-simple-loop.svg)

<div class="box small">

顺序即**数据依赖**：压力修正得到守恒通量 → 多相/湍流/组分/能量全部使用这一份 $\dot m_f$ → 能量更新物性 → 下一轮动量。教材 §3.1–3.2 讲核心，§3.3–3.12 讲每个挂接模块。

</div>

---

## 18. 流动模块共有的“隐含接口”

<!-- _class: small nf -->

| 方法 | `EnergyModel` | `TurbulenceModel` | `MultiSpeciesModel` | `MultiphaseModel`（**虚接口**） |
|---|---|---|---|---|
| 迭代开始 | `beginIteration()` | `beginIteration()` | `beginIteration()` | `beginOuterIteration()` |
| 求解 | `solve(…)` **21 个形参** | `solve(…)` 7 个形参 | `solve(…)` 多个重载 | `solve(MultiphaseContext&)` |
| 时间历史 | `updateTimeHistory()` | `updateTimeHistory(bool&)` | `updateTimeHistory()` | `updateTimeHistory()` |
| 保存/恢复 | `saveState / restoreState` | 同 | 同 | `saveState / restoreState` |
| 外迭代变化量 | `change()` | `change()` | `change()` | `change()` |
| 工厂 | 构造函数 | `makeTurbulenceModel` | `makeMultiSpeciesModel` | `makeMultiphaseModel` |

<div class="columns small">
<div class="box">

**好的范例**：`MultiphaseModel` 用一个 `MultiphaseContext` 结构体把网格、速度、压力、通量、密度、梯度、材料、重力等打包传入，接口只有一个 `solve(context)`。

</div>
<div class="warm">

**可改进**：其余三个模块方法名一致但没有公共基类，`solveStep` 必须逐个 `if (module_)` 调用，每新增模块要在 5 处同步（开始、求解、历史、保存、诊断）。

</div>
</div>

---

## 19. ALE 动网格与几何守恒（GCL）在流动求解器中的落点

<div class="c55">
<div>

**状态量**（`SimpleSolver` 成员）

- `oldNodes_`：上一时间层节点
- `oldCellVolumes_`、`oldOldCellVolumes_`：$V^{n},V^{n-1}$
- `currentFaceSweptVolume_`、`oldFaceSweptVolume_`
- `faceMeshVolumeFlux_`：网格运动体积通量 $w_f\cdot S_f$

**接口**

- `setMeshMotion(newNodes, dt)` → `Mesh::recomputeGeometry()` → 重建梯度、边界几何
- `setInterfaceVelocity(patch, faceVel)`：壁面速度＝结构界面速度

</div>
<div>

边的精确扫过体积（平移不变）：

```cpp
dV = 0.5 * cross(new[node1] - old[node0],
                 old[node1] - new[node0]);
faceMeshVolumeFlux = BDF2
  ? (1.5*dV - 0.5*oldDV)/dt : dV/dt;
```

- 相对质量通量 $\dot m_f-\rho_f\,\dot V^{\text{mesh}}_f$ 进入压力修正
- 所有 `ScalarTransportEquation` 通过 `oldVolumeField` 使用 $V^n$：时间项为 $(\rho V)^{n+1}\!-\!(\rho V)^n$
- 自由流保持误差约 $10^{-14}$（`ale_gcl` 算例，教材 §8.5）

<div class="foot">耦合层只调用 <code>setMeshMotion</code>，不直接触碰 <code>Mesh</code>：几何守恒的细节封装在流动求解器内部。</div>

</div>
</div>

---

## 20. 固体导热、结构、声学：同一 FVM 骨架，不同的未知量位置

<!-- _class: small nf -->

| | `SolidHeatSolver` | `ElasticSolver` | `AcousticSolver` |
|---|---|---|---|
| 未知量 | 单元温度 $T$ | **节点**位移 $(u_x,u_y)$ | **节点**声压 $p'$ |
| 控制体 | 原网格单元 | 中位对偶：顶点＋边中点＋单元心 | 同左 |
| 离散选项 | — | `median_dual`（默认）/ `finite_element` | 同左 |
| 时间 | `steady / euler / bdf2` | 静力 / Newmark + Rayleigh 阻尼 | Newmark / 中心差分 |
| 线性系统 | **复用** `solveScalarTransport` | $K,C$ 稀疏阵，$M$ 集中质量 | $K,C$ 稀疏阵，$M$ 集中质量 |
| 边界 | 定温、零梯度、热流、对流 | 分量位移、牵引力、压力 | 刚壁、阻抗、吸收、振动壁 |
| 教材 | §2.12.5、第7章 | 第4章 | 第5章 |

<div class="box small">

固体导热是“最小完整求解器”（530 行）：把 `massFlux` 置零、打开 `harmonicDiffusivity`，即得热传导，适合作为读懂框架的**第一个求解器**。三者对外暴露的耦合读写函数见第 30 节。

</div>

---

## 21. 节点中心族（弹性 / 声学）的装配与时间推进

<div class="columns">
<div>

### `assembleOperators()`

对每个单元、每个顶点 $a$：

1. 子控制体面积 `polygonArea({顶点, 下一边中点, 单元心, 上一边中点})`
2. 集中质量、体力：`mass_[row] += ρ h · subArea`
3. 两条对偶面段（边中点–单元心）上积分应力/压力梯度 → 刚度 `stiffness_`
4. `finite_element` 分支：Gauss 求积 + $\mathsf B^{\mathsf T}\mathsf D\mathsf B$（三角形 1 点，四边形 $2\times2$）

另外做**自检**：子面积之和＝单元面积；对偶面通量闭合误差 `dualClosureError_`；有限元分支检查形函数梯度和为零。

</div>
<div>

### `advance(dt)` 的 Newmark 步

$$a_0=\tfrac1{\beta\Delta t^2},\ a_1=\tfrac{\gamma}{\beta\Delta t},\ a_2=\tfrac1{\beta\Delta t},\ a_3=\tfrac1{2\beta}-1,\ \ldots$$

- 有效矩阵 $\mathsf K+a_0\mathsf M+a_1\mathsf C$ **按 $\Delta t$ 缓存**（`cachedNewmarkDt_`），$\Delta t$ 不变则不重装、不重分解
- 右端含质量/阻尼历史项；给定自由度（Dirichlet）行置值
- 由 $\mathbf u^{n+1}$ 反推 $\dot{\mathbf u}^{n+1},\ddot{\mathbf u}^{n+1}$
- 步内更新 `currentTime_`（即“提交”）

<div class="warm small">

这两个求解器的形函数/求积（约 115 行）和 Newmark 更新**几乎逐行相同**，见问题 4。

</div>

</div>
</div>

---

## 22. 中子求解器：组合维度与数据布局

<div class="c55">
<div>

| 维度 | 键 | 取值 |
|---|---|---|
| 模型 | `neutron_model` | `sn` / `diffusion` |
| 问题 | `problem_type` | `fixed_source` / `eigenvalue` / `transient` |
| 求积 | `sn_quadrature` | `product_midpoint` / `product_axis` / `level_symmetric` |
| 空间格式 | `sn_scheme` | `upwind` / `second_order`（MUSCL） |
| 加速 | `sn_acceleration` | `none` / `dsa` |
| 时间 | `time_scheme` | `backward_euler` / `crank_nicolson` |

```cpp
int scalarIndex(int g, int c)          { return g*cellCount_ + c; }
int angularIndex(int g, int d, int c)  { return (g*directionCount_ + d)*cellCount_ + c; }
```

</div>
<div>

`initialize()` → `run()` 的流水线：

1. `readConfiguration`：材料/区域/截面/缓发中子
2. $S_N$：`buildQuadrature` → **`buildSnSweepOrder`（Kahn 拓扑排序）** → `buildReflectionMaps` → 可选 `buildDsaOperators`
3. 扩散：`buildDiffusionOperator`（一个“群×单元”大系统）
4. `run()` 按 `problem_` 分派：`solveEigenvalue`（+高阶模、伴随、动力学参数）、`solveFixedSource`、`solveTransient`
5. 输出：Tecplot + `_summary / _history / _modes / _transient` CSV

高级功能集中在 `NeutronAdvanced.cpp`（Rayleigh–Ritz 高阶模、伴随、扰动、瞬态）。教材 §6.2–6.7。

</div>
</div>

---

<!-- _class: divider -->
<!-- _paginate: false -->

# 四、耦合层

## `CoupledSolver` · `InterfaceMapper` · `AitkenRelaxation`

---

## 23. 八种耦合模式一览

<!-- _class: tiny nf -->

| `coupling_type` | 子求解器 | 交换量（正向 / 反向） | 映射 | 迭代 |
|---|---|---|---|---|
| `flow_heat`（CHT） | Simple + SolidHeat | 界面温度 / 热流 | 重叠段守恒 CHT 温度 | Aitken $\omega\in[0.2,2.5]$ |
| `flow_structure`（FSI） | Simple + Elastic | 牵引力 → 节点力；位移、速度 → 流体壁面 | 虚功节点载荷、线性插值、Laplace ALE | Aitken $[0.05,1]$，瞬态回滚 |
| `flow_acoustic` | Simple + Acoustic | $\rho,\ c(T),\ \mathbf U$；Curle 力 | 体积 IDW | 单向（可周期更新背景） |
| `structure_acoustic` | Elastic + Acoustic | 声压→面力；加速度→声学边界 | 面重叠、节点插值 | Aitken，瞬态回滚 |
| `flow_heat_structure`（FTSI） | Simple + SolidHeat + Elastic | CHT；节点温度→热应力；位移→两套网格 | CHT + 单元→节点 + ALE | **两层** Aitken |
| `neutron_flow_heat_msr` | Neutron + Simple | 功率密度；$T,\rho$；体积通量与 $\nu_t$ | 同网格直传或体积平均/功率守恒 | 功率 Aitken $[0.15,1.2]$；瞬态子迭代 |
| `neutron_flow_heat_pwr` | Neutron + SolidHeat + Simple | 同上 + 燃料/冷却剂 CHT | 多边形裁剪功率 + CHT | **三层**（外层功率、内层 CHT） |
| `ale_gcl` | Simple | — | — | 自由流保持测试 |

<div class="foot">依据：<code>coupling/CoupledSolver.cpp</code> 各 <code>runXxx()</code>；教材第7章 §7.2、第8章 §8.2–8.6、第9章 §9.1–9.4。</div>

---

## 24. 分区耦合的通用骨架：代码里的七步

<div class="c40">
<div>

![h:400 分区耦合一个时间步（教材图8.2）](../figures/chap8/fig8-02-partitioned-time-step.svg)

</div>
<div class="small">

1. 构造求解器、`initialize()`、建 `InterfaceMapper`
2. **保存** `saveState()`（瞬态）
3. 迭代 $k$：**回滚** `restoreState()`（$k>1$）
4. 用当前界面估计更新边界/网格/源
5. 推进子域 A → **映射** → 推进子域 B → 映射回界面量
6. `AitkenRelaxation::update` 得 $\mathbf x^{k+1}$，相对残差 $<$ `coupling_tolerance` 且 $k\ge2$ 则停
7. **提交** `commitTimeStep()`，写 CSV

<div class="box">

Aitken：$\omega_k=-\omega_{k-1}\dfrac{(\mathbf r^{k-1})^{\mathsf T}(\mathbf r^k-\mathbf r^{k-1})}{\lVert\mathbf r^k-\mathbf r^{k-1}\rVert^2}$，限幅在 `[min,max]`，分母 $<10^{-30}$ 时保持上一值。

</div>
</div>
</div>

---

## 25. `InterfaceMapper`：按“传什么”选择映射方式

<!-- _class: small -->

| 传递对象 | 函数 | 守恒/一致性性质 |
|---|---|---|
| 面–面（温度、压力） | `mapFaceToFace`、`…Reverse` | 重叠段长度 $L_{ij}$ 加权；反向用同一张表 |
| 面力 → 面力 | `mapFaceToFaceConservative` | $\sum A_tq_t=\sum A_sq_s$（总量守恒） |
| 面力 → 结构节点 | `mapTractionToTargetNodes` | 总力严格守恒；界面重合时力矩、虚功也守恒 |
| CHT 界面温度 | `computeConservativeChtTemperatures` | 每个重叠段同一热流“一进一出”→ 总热流到机器精度 |
| 运动（位移/速度） | `mapNodesToTargetPatchNodes / …Faces` | 线性插值 $N_1=1-\xi,\ N_2=\xi$ |
| 体：强度量（$T,\rho$） | `mapCellScalarVolume`（IDW）、`mapCellAverageVolume` | 体积加权平均，不保总量 |
| 体：广延量（功率） | `mapCellPowerConservative`（Sutherland–Hodgman 裁剪） | 保 $\int q'''\mathrm dV$ |
| ALE 内部网格 | `smoothMeshNodes` | Laplace 光顺；固定/滑移 patch |

<div class="box small">

**原则**（教材 §8.2.5）：力按“积分守恒”传，运动按“插值”传；强度量取平均，广延量保总量。映射表 $L_{ij}$ 在构造时一次生成，之后每次迭代只做稀疏乘法。

</div>

---

## 26. 案例一：共轭传热 `flow_heat` 的数据流

<div class="c55">
<div>

```text
loop k = 1 … max_coupling_iterations
  [T_f, h_f] ← flow.boundaryCellTemperatures / Conductances
  [T_s, h_s] ← solid.boundaryCellTemperatures / Conductances
  对每个重叠段 (j,i):
    1/h_eff = 1/h_f + R_c + 1/h_s
    q_ji    = L_ji · h_eff · (T_f,j − T_s,i)
  T_face,f = T_f − Σ q /(A h_f)      # 两侧用同一 q，
  T_face,s = T_s + Σ q /(A h_s)      # 符号相反 ⇒ 守恒
  Aitken(拼接后的 [T_face,f ; T_face,s])
  flow.setInterfaceTemperature ; solid.setInterfaceTemperature
  flow.solve(...) ; solid.solve(...)
  imbalance = |Q_f + Q_s| / max(|Q_f|,|Q_s|)
  if k ≥ 3 and ΔT < tol and imbalance < 1e-5: break
```

</div>
<div class="small">

- **谁决定温度？** 不是任意一侧，而是由两侧的**传热导纳** $h$ 与接触热阻 $R_c$ 共同决定的界面温度，再以 Dirichlet 形式回写两侧
- **守恒如何保证？** 不依赖迭代收敛：每个重叠段的热流在构造时就对两侧取相反号；教材算例中非匹配 CHT 不平衡 $4.5\times10^{-15}$
- 瞬态：每个 $\Delta t$ 内 `saveState` → 迭代回滚 → `commitTimeStep`
- 对应教材 §7.9（共轭传热与 FTSI）、§8.2

</div>
</div>

---

## 27. 案例二：流固耦合 `flow_structure` 的数据流

<div class="c55">
<div>

```text
loop k = 1 … max_coupling_iterations
  (k>1 且瞬态) flow.restoreState(); structure.restoreState()
  nodes = smoothMeshNodes(ref, interfaceDisp, fixed/slide patches)
  flow.setMeshMotion(nodes, dt)          # ALE + GCL
  flow.setInterfaceVelocity(patch, v_Γ)  # 壁面速度
  flow.advanceCoupledStep / solveSteadyStep
  t_f  = flow.boundaryTractions(patch)
  F_s  = mapTractionToTargetNodes(t_f)   # 虚功一致
  structure.setExternalNodalForces(F_s)
  structure.advance(dt) / solveSteadyStep()
  d̃ = mapNodesToTargetPatchNodes(structure.displacement)
  d_Γ ← Aitken(d_Γ, d̃) ;  r = ‖d̃−d_Γ‖/‖d̃‖
  v_Γ ← (1−ω)v_Γ + ω·mapNodesToTargetPatchFaces(structure.velocity)
  if k ≥ 2 and r < tol: break
flow.commitTimeStep(dt)
```

</div>
<div class="small">

- 界面变量是**位移** $\mathbf d_\Gamma$（教材式 8.2）；流体力、速度都是它的函数
- **附加质量**导致直接来回交换发散，Aitken 一步给出最优松弛（教材 §8.2.3–8.2.4）
- 流体用“试推进 + 最终提交”，结构的 `advance` 自己提交——所以必须**两边都回滚**
- 稳态：不回滚，最后用收敛位移同步一次 ALE 网格
- 对应教材 §8.5、§7.8

</div>
</div>

---

## 28. 案例三：中子—热—流（MSR / PWR）

![h:300 中子—热—流耦合架构](assets/nth-coupling-architecture.svg)

<div class="columns small">
<div>

**MSR**（`neutron_flow_heat_msr`）：  
`setCellThermalState(T, T, ρ/ρ₀)` 与 `setFluidTransport(体积通量, ν_t/Sc)` → `solveCoupledEigenvalue()` → `powerDensity()` → Aitken → `flow.setCellHeatSource()`；瞬态在每步做子迭代，并保存/恢复**两侧**状态。

</div>
<div>

**PWR**（`neutron_flow_heat_pwr`）：外层功率迭代内嵌 **CHT 内层迭代**（流—固热）；功率用 `mapCellPowerConservative` 投影到燃料网格，温度/密度用体积平均回到中子网格。

</div>
</div>

---

## 29. 案例四：流—声与固—声

![h:300 流—声耦合架构](assets/acoustic-coupling-architecture.svg)

<div class="columns small">
<div>

**流 → 声（单向）**：`mapCellScalarVolume` / `mapCellVectorVolume` 把 $\rho,\ c(T)=\sqrt{\gamma RT},\ \mathbf U$ 写入 `acoustic.setCellProperties`；`dipole_patch` 上的流体合力经 `setLiveFlowForce` 生成**零单极子 Curle 偶极源**。

</div>
<div>

**固 ⇄ 声（双向）**：声压 → 结构面力（虚功一致）；结构法向加速度 → `setBoundaryNormalAcceleration`；界面声压做 Aitken，每个 $\Delta t$ 回滚两侧，并累积界面功检查能量。

</div>
</div>

---

## 30. 耦合层对各求解器的接口要求（现状对照）

<!-- _class: tiny nf na -->

| 能力 | `Simple` | `SolidHeat` | `Elastic` | `Acoustic` | `Neutron` |
|---|---|---|---|---|---|
| 保存/回滚 | `saveState` `restoreState` | 同左 | 同左 | 同左 | `saveCoupledState` `restoreCoupledState` |
| 试推进 | `advanceCoupledStep(dt,n)` 返回诊断结构 | `advanceCoupledStep(dt,n)` 返回 `void` | `advance(dt)` | `advance(dt)` | `advanceCoupledTransientStep(dt)` |
| 提交 | `commitTimeStep(dt)` | `commitTimeStep(dt)` | **无**（步内已提交） | **无** | `commitCoupledTransientStep(dt)` |
| 写入 | `setInterfaceTemperature` `setInterfaceVelocity` `setMeshMotion` `setCellHeatSource` | `setInterfaceTemperature` `setInterfaceHeatFlux` `setCellHeatSource` | `setNodalTemperature` `setBoundaryTraction` `setExternalNodalForces` | `setCellProperties` `setBoundaryNormalAcceleration` `setLiveFlowForce` | `setCellThermalState` `setFluidTransport` |
| 读取 | `boundaryTractions` `boundaryHeatFluxes` `volumetricFlux` | `boundaryHeatFluxes` `nodalTemperature` | `nodalDisplacement` `nodalVelocity` | `pressure()` | `powerDensity()` |

<div class="warm small">

同一概念出现 **4 种命名、2 种语义**（试推进后是否已提交；返回 `void` 还是诊断结构），耦合器无法泛化。稳态入口同样各异（`solveSteadyStep` / `solveCoupledEigenvalue`）。

</div>

---

<!-- _class: divider -->
<!-- _paginate: false -->

# 五、验证体系与设计评估

## 回归网 · 优点 · 问题清单

---

## 31. 验证基础设施：程序之外的 Python 层

<!-- _class: small nf -->

<div class="c55">
<div>

```text
generate_*.py   生成 Gmsh 网格与 case.in
      ↓
./multiphysics cases/<name>      （C++ 求解器）
      ↓  *_summary.csv / *.plt / coupling_history.csv
validate_*.py   对比解析解、网格收敛阶、守恒量
      ↓
validation/*_metrics.csv  +  figures/*.svg  +  *.md
```

- `Makefile` 为每个领域提供 `make validate-<域>`，一键运行
- 指标含**通过/误差/参考值**，既是验收，也是**回归基线**
- 耦合层的守恒（热流不平衡、界面功、GCL）也用同样方式落盘

</div>
<div>

| 领域 | 指标文件 | 项数 |
|---|---|---:|
| 中子 | `neutron_metrics.csv` | 28 |
| 核—热—流 | `nth_metrics.csv` | 12 |
| 耦合（标准） | `coupling_metrics.csv` | 7 |
| 耦合（复杂） | `coupling_complex_metrics.csv` | 11 |
| 声学 | 5 个 `acoustic_*` | 51 |
| 结构 | 6 个 `elastic_*` | 68 |
| 组分 / 反应 | 2 个 | 27 |
| 多相 | `multiphase_metrics.csv` | 6 |
| 层流、热/可压缩、凸起、气动声 | 4 个 | 24 |
| **合计** | **22 个 CSV** | **234** |

</div>
</div>

<div class="box small">

这张“指标网”是后续重构最重要的资产：**只要 `make validate-*` 的指标在容差内不变，重构就没有改变物理结果**。

</div>

---

## 32. 设计评估（一）：做得好的地方

<div class="cols3 small">
<div class="card">

### 分层清晰
五个物理求解器互不包含；基础层只依赖 `mesh/`。单场程序可独立编译、独立验证。

</div>
<div class="card">

### 算子复用
`solveScalarTransport` 一份代码服务能量、湍流、组分、固体导热；`GradientScheme`、`MaterialModel`、`MultiphaseModel` 用虚接口隔离变化点。

</div>
<div class="card">

### 守恒内建
单一面通量、`faceSigns`、重叠段热流同进同出、功率裁剪映射；**守恒来自数据结构，而不是事后修正**。

</div>
<div class="card">

### 快速失败
构造期交叉检查（模型组合、patch 名、数组长度），错误信息指出具体键与 patch。

</div>
<div class="card">

### 回滚式耦合
所有求解器可保存/恢复，使 Aitken 紧耦合在瞬态下可行；ALE/GCL 细节封装在流动求解器内。

</div>
<div class="card">

### 验证完备
约 80 个算例、22 个指标 CSV；主要功能都有解析解或基准对照，且可一键复现。

</div>
</div>

---

## 33. 设计评估（二）：问题清单与证据（1/2）

<!-- _class: tiny -->

| # | 问题 | 证据（位置） | 后果 |
|---|---|---|---|
| 1 | **耦合循环重复 8 遍** | `CoupledSolver.cpp` 8 个 `runXxx` 共约 1 537 行（占 1 661 行的 93%）；`AitkenRelaxation` 实例化 8 次；7 步骨架逐个重写 | 新增耦合≈复制 150–300 行；改进收敛判据要改 8 处；CSV 列名各不相同 |
| 2 | **耦合接口无统一契约** | 第 30 节对照表；`PhysicsSolver` 无 save/restore/commit；`NeutronSolver::advance` 忽略 `dt` 直接 `run()` | 耦合器依赖具体类型；“advance 是否提交”靠人记忆，易写出重复推进 |
| 3 | **状态快照手工镜像** | `SimpleSolver.hpp` 有 22 个 `saved*` 成员；Heat 5、Acoustic 7、Elastic 4、Energy 6、Neutron 3；每个在 `saveState` 与 `restoreState` 各写一行 | 新增场忘记保存→回滚后**静默错误**，且只在瞬态耦合算例中暴露 |
| 4 | **节点中心族代码重复** | `Elastic/AcousticSolver::quadraturePoint / shapeGradients` 约 115 行几乎逐行相同（差异仅为报错文字、一处早退条件、逆映射容差 $10^{-13}$ vs $10^{-10}$）；Newmark $a_0\ldots a_5$ 与有效矩阵缓存两处相同 | 修一处漏一处；两个求解器对同一单元的几何行为不一致 |
| 5 | **模块接口隐式、参数爆炸** | `EnergyModel::solve` 21 个形参；`SimpleSolver.cpp` 1 581 行，`solveStep` 约 170 行并硬编码 5 个模块的调用顺序与诊断汇总；动量方程在 `solveMomentum`（约 220 行）中独立装配，与 `ScalarTransport` 并行维护扩散/非正交/对流逻辑 | 新增模块要改 5 处；改一种对流格式要改两处；单元测试几乎不可能 |

---

## 34. 设计评估（二）：问题清单与证据（2/2）

<!-- _class: tiny -->

| # | 问题 | 证据（位置） | 后果 |
|---|---|---|---|
| 6 | **配置无模式** | `Config` 只有 `has/get/require` 与一个 `std::map`，没有“已使用键”记录；缺失键静默取默认值；运行期仍按字符串键取值（`solveStep` 开头、`Elastic::advance` 内的 `elastic_ksp/pc`） | `velocty_relaxation` 之类的拼写错误**不会报错**；无法列出全部可用选项 |
| 7 | **稀疏矩阵与装配** | `SparseMatrix` 为 `vector<map<int,double>>`，每次外迭代重建，再 `setMatrix` 逐行 `MatSetValues`；`ScalarTransport` 对每个约束单元遍历全部单元并 `find`（$O(C\cdot N\log k)$）；`VecSetValue` 逐元素写入 | 网格变大后装配与拷贝成为额外开销；PETSc 无法复用已知稀疏模式（*以上为读码结论，未做剖析*） |
| 8 | **缺少单元测试与可移植构建** | 仅 `Makefile`；`PETSC_DIR` 默认指向某台机器上的绝对路径；README“To-do”自认缺少几何/梯度/读网格单元测试 | 回归只能靠整算例；换机器需手改；无 CI |
| 9 | **文档漂移** | README 仍引用 `Chap5-1…`、`Chap6-acoustic-structure-flow-coupling.md`、`texbook-ppt/`；`acoustic/IMPLEMENTATION_PLAN.md` 称默认 `primary_element`，代码默认为 `MedianDual`；PETSc 版本 Makefile 3.26 与 README 3.21 不一致 | 读者按文档找不到文件，或对默认行为产生误解 |
| 10 | **维度与并行硬编码** | `Vector2` 贯穿所有结构；`PETSC_COMM_SELF`；`main` 拒绝多进程 | 扩展到三维/并行需要改动几乎所有文件（属长期目标，非缺陷） |

---

## 图示：问题 1 的量化——8 个 `runXxx` 与重复的 7 步

![h:400 耦合循环重复量化](assets/framework-coupling-duplication.svg)

<div class="foot">行数按各函数起止行统计（合计约 1 537 行）；7 步骨架对应教材第 8 章 §8.2 的分区时间步。</div>

---

<!-- _class: divider -->
<!-- _paginate: false -->

# 六、改进建议

## 先建安全网，再收敛重复，最后开放扩展

---

## 35. 建议总览与优先级

<!-- _class: small -->

| 代号 | 建议 | 解决问题 | 工作量 | 风险 | 优先级 |
|---|---|---:|---|---|---|
| **A** | CMake + CTest + 单元测试骨架；把 `*_metrics.csv` 固化为回归基线 | 8 | 小–中 | 低 | **P0** |
| **B** | 配置“已使用键”追踪 → 未知键警告；再升级为声明式 `Settings` | 6 | 小→中 | 低 | **P0** |
| **C** | 抽取 `ElementKernel`（形函数/求积）与 `NewmarkIntegrator` | 4 | 小–中 | 低 | **P0** |
| **D** | 统一 `CoupledPhysics` 接口 + `StateRegistry` | 2、3 | 中 | 中 | **P1** |
| **E** | `CouplingKernel` + `Transfer` + 声明式耦合，收敛 8 个 `runXxx` | 1 | 中–大 | 中 | **P1** |
| **F** | 流动 `TransportModule` 基类 + `FlowContext`，拆分 `solveStep`；动量与标量共用面通量装配 | 5 | 中 | 中 | **P1** |
| **G** | CSR 固定稀疏模式、修约束单元循环、方程级 PETSc 前缀 | 7 | 中 | 低 | **P2** |
| **H** | 文档同步与统一监视器/输出（CSV + VTK/XDMF） | 9 | 小 | 低 | **P2** |
| **I** | 维度模板化、MPI 域分解、IQN-ILS、多速率/自适应 $\Delta t$ | 10 | 大 | 高 | **P3** |

<div class="box small">

排序依据：**先做不改物理结果、能保护后续工作的事（A、B、C）**；再做依赖 A 的结构性重构（D、E、F）；最后做依赖 D/E 的能力扩展（I）。

</div>

---

## 36. 建议 D：统一的“可耦合求解器”接口（示意）

<div class="columns">
<div>

```cpp
// fvm/CoupledPhysics.hpp（建议，示意代码）
struct FieldInfo {
  enum class Where { Cell, Node, Face };
  Where where;  int components;
  bool  extensive;          // 广延量→守恒映射
  std::string unit;
};
class CoupledPhysics : public PhysicsSolver {
 public:
  virtual Snapshot snapshot() const = 0;
  virtual void restore(const Snapshot&) = 0;
  virtual void trialStep(double dt) = 0;  // 不提交
  virtual void commit(double dt) = 0;     // 统一语义
  virtual std::vector<FieldInfo> exports() const = 0;
  virtual FieldView exportField(const std::string&) const = 0;
  virtual void importField(const std::string&, const FieldView&) = 0;
};
```

</div>
<div class="small">

**要点**

- `trialStep` / `commit` 把“试推进后是否已提交”的两种语义**统一为一种**；`Elastic/Acoustic::advance` 内部拆成两步即可
- `exportField / importField` 用**字段名**取代 `setInterfaceTemperature` 等专用函数；`FieldInfo.extensive` 让映射层自动选“守恒”或“插值”
- `NeutronSolver::advance(dt)` 改为真正推进一个 $\Delta t$（现为 `run()`）
- 现有专用函数**先保留为薄封装**，旧耦合代码不动，新旧并存

**验收**：`validate-coupling*`、`validate-nth` 指标不变。

</div>
</div>

---

## 37. 建议 E：把 8 个 `runXxx()` 收敛为“一个内核 + 若干传递器”

![h:420 建议的目标架构](assets/framework-target-architecture.svg)

---

## 38. 建议 E：从 8 个函数到声明式耦合——怎么迁移

<div class="columns small">
<div>

### 内核职责
- 保存 → 回滚 → 按**链接顺序**推进 → 残差 → 松弛 → 收敛 → 提交
- 松弛策略可插拔：固定、Aitken（现有）、后续 IQN-ILS
- 统一监视器：每个耦合只声明要记录的量，由内核写 CSV

### 传递器职责
- 包装现有 `InterfaceMapper` 的五类函数，并提供 `conservationError()`
- 按 `FieldInfo.extensive` 选默认方式：广延量→守恒，强度量→平均/插值
- 提供 `adjoint()`，让载荷映射成为运动映射的转置（虚功共轭可检查）

</div>
<div>

### 迁移顺序（每步一个 PR）

| 步骤 | 迁移对象 | 理由 |
|---|---|---|
| 1 | `flow_heat` | 最短（166 行）、单一界面变量、已有精确守恒指标 |
| 2 | `structure_acoustic` | 双向、无 ALE |
| 3 | `flow_structure` | 加入 ALE 与速度传递 |
| 4 | `flow_acoustic` | 单向，用于验证“无迭代”路径 |
| 5 | `flow_heat_structure` | 两层迭代 → 内核**嵌套** |
| 6 | `nth_msr` / `nth_pwr` | 体积映射、三层迭代，最后迁移 |

每步迁移后**旧 `runXxx` 保留一个版本周期**，用同一指标表对比新旧输出。

</div>
</div>

---

## 39. 建议 C：抽取共享的元素核与 Newmark 积分器

<div class="columns">
<div>

```cpp
// mesh/ElementKernel.hpp（建议，示意）
struct QuadPoint { std::array<double,4> N;
                   std::array<Vector2,4> gradN;
                   double weight; };
class ElementKernel {                 // P1/Q1
 public:
  static QuadPoint at(const Mesh&, int cell,
                      double xi, double eta);
  static std::vector<Vector2>
      shapeGradients(const Mesh&, int cell, Vector2 x);
  static constexpr double inverseMapTol = 1e-12;
};
```

```cpp
// fvm/Newmark.hpp（建议，示意）
struct NewmarkCoeffs { double a0,a1,a2,a3,a4,a5;
  static NewmarkCoeffs make(double dt,double beta,double gamma); };
class NewmarkSystem {   // 按 dt 缓存 K + a0 M + a1 C
  void advance(State&, const std::vector<double>& rhs0,
               const Prescribed&);
};
```

</div>
<div class="small">

**做什么**

- 把 `Elastic/AcousticSolver` 中逐行相同的形函数、四边形逆映射、求积移到一个文件，**统一容差**（现有 $10^{-13}$ 与 $10^{-10}$ 不一致）
- 把 Newmark 系数、有效矩阵缓存、Dirichlet 行处理、速度/加速度反推抽成一个类

**收益**：预计减少约 200 行重复（估计值）；之后新增“节点中心”物理（如压电、热—结构瞬态）只需写 $K,C,M$ 的装配。

**为什么是 P0**：改动局部、可由 `validate-elastic*` / `validate-acoustic*` 全面覆盖，是**最安全的第一次重构**。

</div>
</div>

---

## 40. 建议 D/F：`StateRegistry` 与 `TransportModule`

<div class="columns">
<div>

### 状态注册（取代 22 个 `saved*`）

```cpp
class StateRegistry {
 public:
  template <class T> void track(const std::string& name, T& v);
  Snapshot capture() const;
  void     apply(const Snapshot&);
};
// SimpleSolver 构造函数里各注册一次：
state_.track("U",   velocity_.values());
state_.track("p",   pressure_.values());
state_.track("mdot", massFlux_);
if (energy_) energy_->registerState(state_);
```

`saveState/restoreState` 退化为 `capture/apply` 两行；子模块自行注册，**新增场不会漏存**。

</div>
<div>

### 流动模块基类

```cpp
class TransportModule {
 public:
  virtual void beginIteration() = 0;
  virtual void solve(FlowContext&) = 0;   // 参数打包
  virtual void updateTimeHistory() = 0;
  virtual void registerState(StateRegistry&) = 0;
  virtual double change() const = 0;
};
// SimpleSolver::solveStep：
for (auto& m : modules_) m->beginIteration();
...
for (auto& m : modules_) m->solve(ctx);
```

`EnergyModel::solve` 的 21 个形参收进 `FlowContext`；`diagnostics` 由各模块汇报 `change()`，不再在 `solveStep` 里逐个硬编码。

</div>
</div>

---

## 41. 建议 B：配置系统——先“用过的键”，再“声明式模式”

<div class="columns">
<div>

### 第一步（约 20 行，立即可做）

```cpp
class Config {
  mutable std::set<std::string> used_;
  std::string get(const std::string& k, ...) const {
    used_.insert(k);  ...
  }
 public:
  std::vector<std::string> unusedKeys() const;
};
// 每个求解器 run() 结束：
for (auto& k : config.unusedKeys())
  std::cerr << "warning: unused key '" << k << "'\n";
```

可顺带给出“最接近的已知键”（编辑距离）。

</div>
<div>

### 第二步：声明式 `Settings`

```cpp
Settings s(config, "flow");
double au = s.number("velocity_relaxation")
             .range(0, 1).def(0.7).doc("…");
auto   tm = s.choice("time_scheme",
             {"steady","euler","bdf2"}).def("steady");
s.done();    // 未知键 → 报错并提示最接近的键
```

- 构造函数一次读完，求解循环里不再查字符串
- 同一声明可自动生成 README 的“配置项”表，**消除文档漂移**
- 子求解器的 `Config` 可带前缀，为耦合声明式配置做准备

</div>
</div>

<div class="foot">README 的 “Main settings / Neutron configuration …” 目前手写维护；声明式模式后可由程序导出。</div>

---

## 42. 建议 G：线性代数与装配效率

<!-- _class: small -->

| 现状 | 建议 | 说明 |
|---|---|---|
| `SparseMatrix = vector<map<int,double>>`，每次外迭代重建 | **固定稀疏模式 CSR**：由网格邻接一次生成，之后 `values[slot(row,col)] += v` | FVM 的模式只随网格变；ALE 不改拓扑，模式仍有效 |
| `setMatrix`：逐行 `MatSetValues` | 直接 `MatSetValuesCSR`，或 `MatSeqAIJGetArray` 写数值 | 省去 map 遍历与拷贝 |
| 约束单元：对每个约束单元遍历所有单元 `find` | 按行邻接只访问其邻居（模式对称） | 复杂度由 $O(C\cdot N\log k)$ 降到 $O(C\cdot k)$ |
| 所有方程共用同一组字符串选项 | 每个方程设 **PETSc 选项前缀**（`-momentum_ksp_type`、`-pressure_pc_type` …） | README “To-do”已列；便于调参 |
| 动量/压力矩阵数值每轮微变 | `KSPSetReusePreconditioner`（按迭代间隔重建） | 只在有测量依据时启用 |
| 逐元素 `VecSetValue` | `VecGetArray` 批量拷贝 | 小改动 |

<div class="warm small">

**声明**：以上来自读码，**未做性能剖析**。实施前先用 `-log_view` 与简单计时确认热点，再决定顺序；并行化（MPI）依赖本节的“固定模式”与第 44 节的 I 项。

</div>

---

## 43. 建议 A：测试与构建

<div class="columns small">
<div>

### 测试分层

| 层 | 内容 | 现状 |
|---|---|---|
| L0 单元 | 多边形几何、面朝向、Gmsh 2.2/4.1 读取、边界连通；**线性场梯度精确**（扰动网格） | 无（README 自列 To-do） |
| L1 制造解 | 对流/扩散/时间积分的收敛阶（Euler 1、BDF2 2） | 仅个别算例（如 BDF2 固体导热），未系统化 |
| L2 算例 | 现有 `validate-*`（约 234 项指标） | **完备** |
| L3 耦合守恒 | 热流/总力/功率/GCL 不平衡 | 已有 |

</div>
<div>

### 构建与 CI（CMake 为示意）

```cmake
cmake_minimum_required(VERSION 3.20)
project(multiphysics CXX)
find_package(PETSc REQUIRED)        # 取代写死的 PETSC_DIR
add_library(mp_core mesh/*.cpp fvm/*.cpp material/*.cpp)
add_library(mp_flow ...) add_library(mp_neutron ...)
add_executable(multiphysics src/main.cpp)
enable_testing()
add_test(NAME validate_neutron
         COMMAND python cases/validate_neutron.py --run)
```

- 每个物理求解器一个库：**依赖方向由链接关系强制**（`mp_flow` 不能链接 `mp_neutron`）
- 把现有 `*_metrics.csv` 当作**黄金基线**：脚本比较“新输出 vs 基线 ± 容差”
- CI：Linux 容器内 PETSc + `make validate-*` 的子集

</div>
</div>

---

## 44. 建议 H/I：输出、文档与长期能力

<div class="columns small">
<div>

### H：近期可做（小）
- **文档单一事实源**：把“章节 ↔ 源文件”表放在一处（本讲第 2 节即可），README 与 `IMPLEMENTATION_PLAN.md` 改为引用它
- **监视器**：一个 `ConvergenceMonitor` 取代各求解器手写 CSV 表头与 46 处 `std::cout`
- **VTK/XDMF 输出**：Tecplot 仅支持 ASCII；VTK 可在 ParaView 中免费查看，且便于大网格

</div>
<div>

### I：长期（先决条件在括号内）

| 能力 | 先决条件 |
|---|---|
| 界面拟牛顿 **IQN-ILS** / Anderson（教材 §8.2.4 已提及） | D、E |
| **多速率**子循环（教材 §7.10） | D、E（统一快照/提交语义） |
| 自适应 $\Delta t$、变步长 BDF2 | 时间层历史抽象 |
| **MPI** 域分解 | G（固定模式）、`Field` 的幽灵单元 |
| 三维 | `Vector<D>`；网格/算子模板化 |
| 更多 BC | 共享的 patch → 条件解析器 |

</div>
</div>

---

## 45. 迁移路线：每一步都由现有指标网守护

<!-- _class: small -->

| 阶段 | 内容 | 验收 | 估计投入 |
|---|---|---|---|
| **0** | A（CMake/CTest + 指标基线）、B 第一步（未知键警告）、H 文档同步 | 全部 `validate-*` 通过；告警清单评审 | 1–2 周 |
| **1** | C（元素核 + Newmark）；G 中“约束单元循环”；`StateRegistry` 先在 `EnergyModel`、`TurbulenceModel` 试点 | `validate-elastic*`、`acoustic*`、`thermal`、`turbulence` 指标不变 | 2–4 周 |
| **2** | D（`CoupledPhysics`）与 E（内核 + 传递器），按第 38 节顺序逐个迁移 | 每迁一个耦合，`validate-coupling*` / `nth` 的对应指标在原容差内；新旧输出并存对比 | 4–8 周 |
| **3** | F（`TransportModule`）、G 其余、B 第二步（`Settings`） | 全部指标 + 性能基线（-log_view）无退化 | 3–6 周 |
| **4** | I 的各项能力，按需求取舍 | 新增算例 + 新指标 | 视目标而定 |

<div class="box small">

投入为**粗略估计**，仅用于排序，不构成承诺。关键纪律：**每个阶段的 PR 只改结构、不改数值**；若某项指标移动，就当作缺陷定位，而不是更新基线。

</div>

---

## 46. 新增一个物理场或耦合：现在 vs 重构后

<!-- _class: small -->

| 任务 | 现状需要做的事 | 重构后 |
|---|---|---|
| **新增物理场**（如压电） | ① 新建 `XSolver`，实现 `PhysicsSolver`；② 在 `main.cpp` 加 `else if`；③ 为耦合再写 `saveState/restoreState/set*/get*` 并手工镜像状态；④ 在 `CoupledSolver` 加 `#include` 与 `runX` | 实现 `CoupledPhysics`（含 `snapshot/trialStep/commit/exportField`），一行 `REGISTER_SOLVER("piezo", XSolver)` |
| **新增耦合**（如声—流—固三场） | 复制最接近的 `runXxx`，改 150–300 行；自写 CSV；自写收敛判据 | 在算例中声明 `[coupling]`：求解器列表、链接、传递器、松弛策略；必要时只新增一个 `Transfer` |
| **新增边界条件** | 在对应的 `*BoundaryConditions` 加枚举 + 解析 + 取值函数；七套互不通用 | 共享 patch 解析器 + 各物理注册自己的条件类型 |
| **新增对流格式（如 QUICK）** | 要改 `ScalarTransport.cpp` 与 `SimpleSolver::solveMomentum` 两处（动量独立装配） | 抽出 `ConvectionScheme` 策略与共享面通量装配，只改一处；加 L1 制造解测试 |
| **新增线性求解选项** | 各求解器自己拼字符串 | 选项前缀 + 命令行一处配置 |

<div class="foot">重构时应保持不变的部分：<code>ScalarTransport</code> 的装配顺序、<code>GradientScheme</code> 策略、<code>InterfaceMapper</code> 的守恒构造——它们是现有验证指标的来源。</div>

---

## 47. 读代码的推荐路线与课堂练习

<div class="columns small">
<div>

### 阅读顺序（对照教材）

1. `mesh/Mesh.hpp` → `Mesh.cpp::buildGeometry`（§2.3）
2. `fvm/Operators.*` → `fvm/ScalarTransport.cpp`（§2.5–2.8）
3. `heat/SolidHeatSolver.cpp`：最小完整求解器（§2.12.5）
4. `flow/SimpleSolver.cpp::solveStep`、`correctPressure`（§3.1–3.2）
5. `elastic/ElasticSolver.cpp::advance`（§4.6）
6. `neutron/NeutronSolver.cpp::run`（§6.5）
7. `coupling/InterfaceMapper.cpp::computeConservativeChtTemperatures`（§7.9）
8. `coupling/CoupledSolver.cpp::runFlowHeat` → `runFlowStructure`（§8.2）

</div>
<div>

### 练习（由易到难）

1. 在 `Config` 中实现**未使用键警告**，并用 `cases/cavity` 的一个拼错的键验证（建议 B）
2. 写一个单元测试：在**扰动网格**上验证 Gauss 与最小二乘梯度对线性场精确（建议 A，README 已列）
3. 给 `ScalarTransport` 增加 QUICK 格式，并用制造解测收敛阶（教材 §2.6）
4. 把 `ElasticSolver` 与 `AcousticSolver` 的四边形逆映射合并，比较统一容差前后的验证指标（建议 C）
5. 把 `runFlowHeat` 改写成 `CouplingKernel` 的一个实例（建议 E 的原型）

</div>
</div>

---

## 48. 小结

<div class="cols3 small">
<div class="card">

### 现状
**分层干净、守恒内建、验证完备**：`mesh → fvm → 求解器 → coupling` 单向依赖；一个 `solveScalarTransport` 服务能量、湍流、组分、固体导热；约 234 项指标可一键复现。

</div>
<div class="card">

### 主要短板
**耦合层没有抽象**：8 个重复循环、4 套命名 × 2 种语义的接口、22 个手工镜像的 `saved*` 成员；外加配置无模式、缺单元测试。

</div>
<div class="card">

### 下一步
**先建网（A）、再收敛（C→D→E→F）、最后扩展（I）**；每一步只改结构不改数值，由现有指标网守护。

</div>
</div>

<div class="box">

**一句话**：这个程序的基础层已经是“教材级”的好设计；下一阶段的价值在于把耦合层从“8 个例子”变成“1 个框架”，使新增物理场或耦合的成本由数百行降到数十行。

</div>

<div class="foot">配套文件：<code>textbook/ppt/software-framework-design.md</code>；图件位于 <code>textbook/ppt/assets/framework-*.svg</code>。</div>
