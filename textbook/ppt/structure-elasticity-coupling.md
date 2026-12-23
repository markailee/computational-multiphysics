---
marp: true
theme: default
size: 16:9
paginate: true
math: mathjax
footer: 计算多物理场 · 结构力学与流—固—热耦合：直观解释、完整推导与算例
---
<style>
section{font-family:"Noto Sans CJK SC","Microsoft YaHei",Arial,sans-serif;background:#f7fafc;color:#183247;font-size:23px;line-height:1.38;padding:34px 48px 38px}
h1{color:#0d3f60;font-size:39px;border-bottom:3px solid #168096;padding-bottom:9px;margin:0 0 17px}
h2{color:#0d3f60;font-size:28px;border-bottom:2px solid #c9dfe5;padding-bottom:5px;margin:0 0 12px}
h3{color:#137c8b;font-size:22px;margin:4px 0 7px}
strong{color:#0d6370} em{color:#d66b38;font-style:normal;font-weight:600}
ul,ol{margin:4px 0;padding-left:1.25em} li{margin:5px 0} p{margin:5px 0}
table{font-size:17px;width:100%;border-collapse:collapse;margin:6px 0} th{background:#e2eff2;color:#0d3f60} th,td{padding:5px 7px;border-bottom:1px solid #bdccd6}
.tiny table{font-size:14.5px}.small table{font-size:16px}
code{background:#eaf0f4;color:#103e58;font-size:.88em;padding:1px 5px;border-radius:4px} pre{font-size:16px;line-height:1.3;padding:10px 13px;background:#edf3f7;border-radius:8px}
.columns{display:grid;grid-template-columns:1fr 1fr;gap:20px;align-items:start}.cols3{display:grid;grid-template-columns:1fr 1fr 1fr;gap:15px;align-items:start}.c55{display:grid;grid-template-columns:56% 42%;gap:18px;align-items:start}.c45{display:grid;grid-template-columns:42% 56%;gap:18px;align-items:start}
.small{font-size:19px}.tiny{font-size:16px}.box,.warm,.card{border-radius:7px;padding:9px 13px;margin-top:7px}.box{background:#e7f1f5;border-left:5px solid #137c8b}.warm{background:#fff1e8;border-left:5px solid #ef8354}.card{background:#fff;border:1.5px solid #c9dfe5}.center{text-align:center}.foot{font-size:17px;color:#536c7c;margin-top:12px}
img{display:block;margin:5px auto;max-width:100%;max-height:420px;object-fit:contain}
section.lead{background:linear-gradient(135deg,#eaf3f6,#f7fafc 60%,#e4f1f5);display:flex;flex-direction:column;justify-content:center}section.lead h1{font-size:45px;border:0}section.lead h2{font-size:26px;border:0;color:#137c8b}
section.divider{background:linear-gradient(135deg,#0d3f60,#137c8b);color:#fff;display:flex;flex-direction:column;justify-content:center}section.divider h1{color:#fff;border-color:#ef8354}section.divider h2{color:#cceef5;border:0;font-weight:400}
section::after{color:#6c8391;font-size:15px}
</style>

<!-- _class: lead -->
<!-- _paginate: false -->

# 结构力学与流—固—热耦合

## 直观解释 + 逐步推导 + 46组结构计算与12组流—固—热耦合计算

<div class="foot">对应教材：第4章（结构静力学与动力学）、第7章（流—固—热耦合与结构热应力）；结果取自当前 validation CSV 指标表</div>

---

## 1. 先建立三个直观问题

<div class="cols3">
<div class="card">

### 结构怎样受力？
外力推它，内部应力抵抗它。
把任意一小块切出来，**切面上的面力与体力、惯性力必须平衡**。
有限体积法就是对每个节点周围的一小块做这件事。

</div>
<div class="card">

### 两套网格怎样传话？
流体用单元中心，结构用节点，网格还不重合。
传过去的**总力、总热量不能变**，
做的功也不能凭空多出来。

</div>
<div class="card">

### 为什么要来回迭代？
流体压结构，结构变形又改变流道。
单算一遍只回答了一半；必须反复交换，直到**两边都认可同一个界面状态**。

</div>
</div>

<div class="box">

贯穿全稿的一条检查线：**单场先收敛 → 界面守恒 → 耦合收敛 → 整体不变量成立**。
"残差很小"和"结果正确"不是同一件事。

</div>

---

## 2. 记号：先分清几套几何与几类变量

| 记号 | 含义 | 存放位置 |
|---|---|---|
| $\mathbf u,\ \mathbf d$ | 结构位移场；全部节点位移组成的向量 | 节点 |
| $\boldsymbol\varepsilon,\ \boldsymbol\sigma$ | 应变、应力 | 原始单元（跨单元可跳变） |
| $\Omega_e,\ \Omega_a$ | 原始单元；节点 $a$ 的中位对偶控制体 | 几何 |
| $\Gamma_{a,e}$ | 单元 $e$ 内部属于节点 $a$ 的对偶面 | 通量积分处 |
| $\mathbf U,\ P,\ T_f$ | 流体速度、压力、温度 | 单元中心 |
| $T_s$ | 固体温度（导热求解器） | 单元中心 |
| $\mathbf U_g,\ \delta V_f$ | 网格速度；面扫过体积 | 流体网格面 |
| $\mathbf F_{f\to s},\ \mathbf F_{\mathrm{th}}$ | 流体作用于结构的节点力；热载荷 | 结构节点 |
| $\mathbf H_{f\leftarrow s}$ | 结构节点运动到流体界面的插值算子 | 界面 |

<div class="warm">

两套几何对象不要混：**原始单元**定义形函数、材料和应力；**节点控制体**用来列力平衡。

</div>

---

## 3. 控制方程：两句话就能记住

<div class="columns">
<div class="card">

### 结构：节点小块上的牛顿第二定律
$$
\rho\,\ddot{\mathbf u}=\nabla\cdot\boldsymbol\sigma+\mathbf b
$$
$$
\boldsymbol\sigma=\mathbf D\,(\boldsymbol\varepsilon-\boldsymbol\varepsilon_{\mathrm{th}})
$$
质量×加速度 = 切面上的面力 + 体力。

</div>
<div class="card">

### 耦合界面：两边说同一件事
$$
\mathbf U_f=\dot{\mathbf d}_\Gamma,\qquad \boldsymbol\sigma_f\mathbf n_f+\boldsymbol\sigma_s\mathbf n_s=\mathbf 0
$$
$$
T_f=T_s,\qquad \mathbf q_f\cdot\mathbf n_f+\mathbf q_s\cdot\mathbf n_s=0
$$
速度连续、面力平衡；温度连续、热流守恒。

</div>
</div>

<div class="box">

全稿约定：小变形、线弹性结构（除特别说明）；结构内力写在左端，$\mathbf M\ddot{\mathbf d}+\mathbf K\mathbf d=\mathbf F$，$\mathbf K$ 为正刚度。

</div>

---

## 4. 讲义路线：与教材章节一一对应

| 部分 | 内容 | 教材 |
|---|---|---|
| Track A | 控制方程 → 形函数 → 中位对偶离散 → 三维 → 边界载荷 → 静力/动力求解 → 验证 | §4.1—4.7 |
| Track B | 耦合观点 → ALE 与 GCL → 守恒映射 → 动网格 → 共轭传热与热应力 → 分区策略 → 软件与验证 | §7.2—7.11 |
| 算例篇 | 每组回答：**怎样算、和什么比、得到什么** | §4.3、4.6、7.8.6、7.9.4 |

```bash
make -j
make validate-elastic            # 第4章：46组结构算例
make validate-coupling           # 第7章及第8章的标准耦合算例
make validate-coupling-complex   # 复杂耦合算例
```

<div class="small">

单个算例：`./multiphysics cases/elastic_cook/refined.in`、`./multiphysics cases/coupled_flow_heat/case.in`

</div>

---

<!-- _class: divider -->
<!-- _paginate: false -->
<!-- _footer: "" -->

# Track A · 结构静力学与动力学

## 教材第4章：控制方程 → 插值 → 离散 → 载荷与边界 → 求解 → 验证

---

## A1. 运动学、本构与力平衡（教材4.1.1）

<div class="columns">
<div>

**第一步：位移怎样变成应变**（小变形）
$$
\boldsymbol\varepsilon=\tfrac12\left(\nabla\mathbf u+\nabla\mathbf u^{\mathrm T}\right)\tag{5.163}
$$
**第二步：应变怎样变成应力**
$$
\boldsymbol\sigma=\mathsf C:\boldsymbol\varepsilon,\qquad \sigma_{ij}=C_{ijkl}\varepsilon_{kl}\tag{5.164}
$$
各向同性材料只需 $(E,\nu)$ 或 $(\lambda,\mu)$。

</div>
<div>

**第三步：动量平衡**
$$
\rho\frac{\partial^2\mathbf u}{\partial t^2}=\nabla\cdot\boldsymbol\sigma+\mathbf b\tag{5.165}
$$
$\mathbf b$：单位体积体力（重力、离心力、电磁力）。

<div class="box">

直观理解：应力的**散度**是一个小块六个面上面力之和除以体积。均匀应力场前后面抵消，不产生净力。

</div>
</div>
</div>

---

## A2. 边界条件按分量给定；分清四类分析（教材4.1.1）

$$
\mathbf u=\overline{\mathbf u}\ \text{在}\ \Gamma_u,\qquad \boldsymbol\sigma\mathbf n=\overline{\mathbf t}\ \text{在}\ \Gamma_t,\qquad \Gamma_{u,i}\cup\Gamma_{t,i}=\partial\Omega,\ \Gamma_{u,i}\cap\Gamma_{t,i}=\varnothing\tag{5.166}
$$

<div class="box">

**每个位移分量单独划分边界**：$x$ 向对称面要求 $u_x=0$ 且 $t_y=0$，同一条边上一个分量是位移约束、另一个是自然边界。

</div>

| 分析类型 | 方程 | 说明 |
|---|---|---|
| 静力 | $\nabla\cdot\boldsymbol\sigma+\mathbf b=\mathbf 0$　(5.168) | 惯性可忽略 |
| 准静态 | 每个载荷时刻各解一次静力 | 无惯性、无阻尼 |
| 瞬态动力 | (5.165) 加初值 $\mathbf u_0,\mathbf v_0$　(5.167) | 时间推进 |
| 稳态简谐 | 频域复数方程 | *惯性仍在*，只是幅值与相位不再变化 |

---

## A3. 未知量放在哪里（教材4.1.2）

<div class="columns">
<div>

**单元中心法**
- 位移存单元中心，控制体即网格单元
- 单元面两侧需重构位移梯度和面力
- 材料跳变处需要特别处理

**格点法（本章采用）**
- 位移存**节点**，围绕节点重构对偶控制体
- 材料与应力存原始单元
- 位移天然连续；应力允许跨单元跳变

</div>
<div>

![w:520](assets/c0-primary-elements.svg)

<div class="small">

原始单元上的 $C^0$ 场：共享节点给出连续位移。格点型有限体积法在此之上再构造节点控制体。

</div>
</div>
</div>

---

## A4. 有限体积法还是有限元法（教材4.1.3）

| 项目 | 格点型有限体积法 | 位移有限元法 |
|---|---|---|
| 基本未知量 | 节点位移 | 节点位移 |
| 方程来源 | 节点控制体**积分力平衡** | 加权余量 / 虚功原理 |
| 应力项 | 对偶面上的**面力通量** | 单元内 $\int\mathbf B^{\mathrm T}\boldsymbol\sigma$ |
| 质量矩阵 | 按控制体集中为对角阵 | 一致或集中质量 |
| 局部守恒 | 控制体上直接成立 | 由弱形式与后处理分析 |

<div class="warm">

**辨析**：若取消对偶控制体，直接在原单元上以 $N_a$ 为权函数积分并分部积分，得到的就是标准 $P_1/Q_1$ Galerkin **有限元**，不能称为有限体积法。借用形函数算梯度，不等于做了 Galerkin 离散。

</div>

<div class="small">

代码中两者并存：`elastic_discretization = median_dual`（默认）与 `finite_element`（同网格对照）。

</div>

---

## A5. 形函数的三条性质（教材4.2.1）

$$
\mathbf u^e(\mathbf x,t)=\sum_{a=1}^{n_e}N_a(\mathbf x)\,\mathbf u_a(t)\tag{5.169}
$$

$$
N_a(\mathbf x_b)=\delta_{ab},\qquad \sum_aN_a=1,\qquad \sum_a\nabla N_a=\mathbf 0\tag{5.170}
$$

| 性质 | 保证什么 | 程序里怎样查 |
|---|---|---|
| $N_a(\mathbf x_b)=\delta_{ab}$ | 节点处取节点值 | 在节点上逐个求值 |
| $\sum N_a=1$ | 刚体平移被精确表示 | 任意点求和 |
| $\sum\nabla N_a=0$ | 刚体平移不产生应变 | 梯度和（现有算例 $\le1.02\times10^{-12}$） |

<div class="box">

等参单元用同一组 $N_a$ 插值几何坐标，因而还能精确表示线性位移场，即刚体运动与常应变状态。

</div>

---

## A6. 三节点三角形：常应变单元（教材4.2.2）

设 $u=a_1+a_2x+a_3y$，代入三个节点值解出系数：

$$
A_e=\tfrac12\left[(x_2-x_1)(y_3-y_1)-(x_3-x_1)(y_2-y_1)\right]\tag{5.171}
$$

$$
N_a=\frac{\alpha_a+\beta_ax+\gamma_ay}{2A_e},\qquad \beta_1=y_2-y_3,\ \gamma_1=x_3-x_2,\ \alpha_1=x_2y_3-x_3y_2\ (\text{轮换})\tag{5.172}
$$

$$
\frac{\partial N_a}{\partial x}=\frac{\beta_a}{2A_e},\qquad \frac{\partial N_a}{\partial y}=\frac{\gamma_a}{2A_e}\tag{5.173}
$$

- 梯度是**常数** → 单元内应变、应力为常数（CST）。
- 顺时针编号给出负面积：应交换节点统一为逆时针，不要在公式里混用绝对值和有向面积。

---

## A7. 四边形、四面体、六面体（教材4.2.3）

$$
\text{Q4:}\quad N_a=\tfrac14(1+\xi_a\xi)(1+\eta_a\eta),\qquad(\xi,\eta)\in[-1,1]^2\tag{5.174}
$$

$$
\text{Tet4:}\quad N_1=1-\xi-\eta-\zeta,\ N_2=\xi,\ N_3=\eta,\ N_4=\zeta\tag{5.175}
$$

$$
\text{Hex8:}\quad N_a=\tfrac18(1+\xi_a\xi)(1+\eta_a\eta)(1+\zeta_a\zeta)\tag{5.176}
$$

| 单元 | 梯度 | 实现要点 |
|---|---|---|
| Q4 | 随位置变化 | 在面积分点逐点计算 |
| Tet4 | 常数（常应变） | 对 $[1\ x_a\ y_a\ z_a]$ 求逆一次得到全部系数 |
| Hex8 | 随位置变化 | 先固定节点编号约定，再定义面与控制体拓扑 |

---

## A8. 等参映射：怎样得到物理坐标下的梯度（教材4.2.4）

$$
\mathbf x(\boldsymbol\xi)=\sum_aN_a(\boldsymbol\xi)\,\mathbf x_a,\qquad
J_{ij}=\frac{\partial x_i}{\partial\xi_j}=\sum_ax_{a,i}\frac{\partial N_a}{\partial\xi_j}\tag{5.177–5.178}
$$

链式法则 $\nabla_{\boldsymbol\xi}N_a=\mathbf J^{\mathrm T}\nabla_{\mathbf x}N_a$，因此

$$
\boxed{\nabla_{\mathbf x}N_a=\mathbf J^{-\mathrm T}\nabla_{\boldsymbol\xi}N_a}\tag{5.179}
$$

$$
\int_{\Omega_e}\phi\,\mathrm d\Omega\approx\sum_qw_q\,\lvert\det\mathbf J_q\rvert\,\phi_q\tag{5.180}
$$

<div class="warm">

注意是 $\mathbf J^{-\mathrm T}$ 不是 $\mathbf J^{-1}$。解小线性系统即可，不必显式求逆。$\det\mathbf J=0$ 表示映射退化；单元内变号表示单元翻转。二维乘厚度 $h$；轴对称还要加环向应变与 $2\pi r$。

</div>

---

## A9. 应变—位移矩阵 $\mathbf B$（教材4.2.5）

<div class="columns">
<div>

工程记法
$$
\boldsymbol\varepsilon_v=[\varepsilon_{xx},\ \varepsilon_{yy},\ \gamma_{xy}]^{\mathrm T},\quad \gamma_{xy}=2\varepsilon_{xy}
$$
$$
\boldsymbol\sigma_v=[\sigma_{xx},\ \sigma_{yy},\ \sigma_{xy}]^{\mathrm T}
$$

$$
\mathbf B_a=\begin{bmatrix}N_{a,x}&0\\0&N_{a,y}\\N_{a,y}&N_{a,x}\end{bmatrix}\tag{5.181}
$$

</div>
<div>

$$
\boldsymbol\varepsilon_v=\mathbf B_e\mathbf d_e=\sum_a\mathbf B_a\mathbf u_a
$$

<div class="box">

直观理解：第一行是 $x$ 向拉伸，第二行是 $y$ 向拉伸，第三行是直角的减小量。

</div>

<div class="warm">

工程剪应变 $\gamma_{xy}$ 与剪应力 $\sigma_{xy}$ 配对使用，**不能再乘 2**。混用张量剪应变会使剪切刚度相差两倍。

</div>
</div>
</div>

---

## A10. 弹性矩阵：平面应力与平面应变（教材4.2.5）

$$
\mu=\frac{E}{2(1+\nu)},\quad \lambda=\frac{E\nu}{(1+\nu)(1-2\nu)},\quad \lambda^*=\frac{2\mu\lambda}{\lambda+2\mu}=\frac{E\nu}{1-\nu^2}\tag{5.182–5.183}
$$

$$
\mathbf D=\begin{bmatrix}2\mu+\bar\lambda&\bar\lambda&0\\\bar\lambda&2\mu+\bar\lambda&0\\0&0&\mu\end{bmatrix}\tag{5.184}
$$

| | 平面应力（薄板） | 平面应变（长柱体） |
|---|---|---|
| 假设 | $\sigma_{zz}=0$ | $\varepsilon_{zz}=0$ |
| $\bar\lambda$ | $\lambda^*$ | $\lambda$ |
| 热应力系数 $\beta_{\mathrm{th}}$ | $E\alpha_T/(1-\nu)$ | $E\alpha_T/(1-2\nu)$ |
| $\sigma_{zz}$ | $0$ | $\nu(\sigma_{xx}+\sigma_{yy})-E\alpha_T\Delta T$ |

<div class="small">

$\sigma_{\mathrm{vM}}=\sqrt{\sigma_{xx}^2+\sigma_{yy}^2+\sigma_{zz}^2-\sigma_{xx}\sigma_{yy}-\sigma_{yy}\sigma_{zz}-\sigma_{zz}\sigma_{xx}+3\sigma_{xy}^2}$。平面应变后处理漏掉 $\sigma_{zz}$ 会算错 von Mises 应力。

</div>

---

## A11. 三维的 $\mathbf B$ 与 $\mathbf D$（教材4.2.5）

$$
\boldsymbol\varepsilon_v=[\varepsilon_{xx},\varepsilon_{yy},\varepsilon_{zz},\gamma_{xy},\gamma_{yz},\gamma_{zx}]^{\mathrm T}
$$

<div class="c45 small">
<div>

$$
\mathbf B_a=\begin{bmatrix}N_{a,x}&0&0\\0&N_{a,y}&0\\0&0&N_{a,z}\\N_{a,y}&N_{a,x}&0\\0&N_{a,z}&N_{a,y}\\N_{a,z}&0&N_{a,x}\end{bmatrix}\tag{5.185}
$$

</div>
<div>

$$
\mathbf D=\begin{bmatrix}\lambda+2\mu&\lambda&\lambda&&&\\\lambda&\lambda+2\mu&\lambda&&&\\\lambda&\lambda&\lambda+2\mu&&&\\&&&\mu&&\\&&&&\mu&\\&&&&&\mu\end{bmatrix}\tag{5.186}
$$

</div>
</div>

<div class="box">

有热应变或本征应变时用 $\boldsymbol\sigma=\mathbf D(\boldsymbol\varepsilon-\boldsymbol\varepsilon_0)$，不要把热应力叠加到已平衡的节点力上。各向异性材料只换 $\mathbf D$，离散形式不变。

</div>

---

## A12. 节点对偶控制体（教材4.3.1）

![w:1000](assets/median-dual-vs-fem-structure.svg)

$$
\Omega_a=\bigcup_{e\in\mathcal E_a}\Omega_{a,e},\qquad \sum_{a\in\mathcal N_e}\lvert\Omega_{a,e}\rvert=\lvert\Omega_e\rvert\tag{5.187}
$$

<div class="small">

依次连接边中点与单元中心。三角形 $\lvert\Omega_{a,e}\rvert=A_e/3$；矩形、平行四边形 $A_e/4$；**畸变四边形要直接算多边形面积**。

</div>

---

## A13. 惯性项与集中质量（教材4.3.2）

在控制体上积分动量方程：

$$
\int_{\Omega_a}\rho\ddot{\mathbf u}\,\mathrm d\Omega=\int_{\Omega_a}\nabla\cdot\boldsymbol\sigma\,\mathrm d\Omega+\int_{\Omega_a}\mathbf b\,\mathrm d\Omega\tag{5.188}
$$

假设节点加速度代表整个控制体的平均加速度：

$$
\int_{\Omega_a}\rho\ddot{\mathbf u}\,\mathrm d\Omega\approx m_a\ddot{\mathbf u}_a,\qquad m_a=\sum_{e\in\mathcal E_a}\rho_e\,h\,\lvert\Omega_{a,e}\rvert\tag{5.189}
$$

<div class="columns">
<div class="box">

**好处**：质量阵对角；存储省、显式计算方便；总质量自动守恒。

</div>
<div class="warm">

**代价**：单元内惯性分布被简化；高频与波动问题要检查频率和波速误差。

</div>
</div>

---

## A14. 应力散度 → 对偶面面力通量（教材4.3.3）

$$
\int_{\Omega_a}\nabla\cdot\boldsymbol\sigma\,\mathrm d\Omega=\sum_{e\in\mathcal E_a}\int_{\Gamma_{a,e}}\boldsymbol\sigma_e\mathbf n\,\mathrm d\Gamma+\int_{\Gamma_{a,t}}\overline{\mathbf t}\,\mathrm d\Gamma\tag{5.190}
$$

<div class="columns">
<div>

$$
\begin{bmatrix}t_x\\t_y\end{bmatrix}=\begin{bmatrix}\sigma_{xx}n_x+\sigma_{xy}n_y\\\sigma_{xy}n_x+\sigma_{yy}n_y\end{bmatrix}\tag{5.191}
$$
$$
\mathbf A_s=A_s\mathbf n_s=(\Delta y_s,\,-\Delta x_s)\tag{5.192}
$$

</div>
<div>

$$
\begin{gathered}\mathsf N(\mathbf n)=\begin{bmatrix}n_x&0&n_y\\0&n_y&n_x\end{bmatrix}\\\mathbf t=\mathsf N(\mathbf n)\,\boldsymbol\sigma_v\end{gathered}\tag{5.193}
$$

<div class="box">

逆时针走控制体边界时 (5.192) 给外法向。闭合控制体必须有 $\sum_s\mathbf A_s=\mathbf 0$。

</div>
</div>
</div>

---

## A15. 由形函数导出控制体刚度（教材4.3.4）

把内部对偶面上的面力移到左端，定义内力：

$$
\mathbf f_{\mathrm{int},a}=-\int_{\Gamma_{a,\mathrm{int}}}\mathbf t\,\mathrm d\Gamma=\sum_{e\in\mathcal E_a}\sum_{b\in\mathcal N_e}\mathbf K^e_{ab}\mathbf u_b\tag{5.194}
$$

代入 $\boldsymbol\sigma_v=\mathbf D\mathbf B_e\mathbf d_e$ 得到 $2\times2$ 刚度块：

$$
\boxed{\mathbf K^e_{ab}=-h\int_{\Gamma_{a,e}}\mathsf N(\mathbf n)\,\mathbf D\,\mathbf B_b\,\mathrm d\Gamma}\approx-h\sum_qw_q\,\mathsf N(\mathbf n_q)\,\mathbf D_q\,\mathbf B_{b,q}\tag{5.195–5.196}
$$

<div class="box">

读法：**节点 $b$ 的单位位移**在单元里造出应力，应力在**节点 $a$ 的对偶面**上给出面力，这个力就是 $\mathbf K_{ab}$ 的一列（带负号）。

</div>

---

## A16. 为什么三角形上与有限元完全一样（教材4.3.4）

节点1的对偶面：边12中点 $\mathbf m_{12}$ → 质心 → 边31中点 $\mathbf m_{31}$。两段有向切矢量之和为 $\mathbf m_{31}-\mathbf m_{12}=\tfrac12(\mathbf x_3-\mathbf x_2)$，旋转 $90^\circ$：

$$
\int_{\Gamma_{1,e}}\mathbf n\,\mathrm d\Gamma=\tfrac12\begin{bmatrix}y_3-y_2\\x_2-x_3\end{bmatrix}=-A_e\nabla N_1
$$

代入 (5.195)，利用 $\mathsf N(\nabla N_a)=\mathbf B_a^{\mathrm T}$：

$$
\mathbf K^{e,\mathrm{FVM}}_{ab}=-h\,\mathsf N\Big(\int_{\Gamma_{a,e}}\mathbf n\,\mathrm d\Gamma\Big)\mathbf D\mathbf B_b=h\,A_e\,\mathbf B_a^{\mathrm T}\mathbf D\mathbf B_b=\mathbf K^{e,\mathrm{FEM}}_{ab}
$$

<div class="warm">

系数是**整个三角形面积** $A_e$，不是子控制体 $A_e/3$。这是常梯度与中位对偶几何共同产生的**特殊**等价，不能据此把原单元有限元称作有限体积法。

</div>

---

## A17. 手算一遍：单位直角三角形（补充例题）

节点 $(0,0),(1,0),(0,1)$，$A=\tfrac12$，取 $E=1,\ \nu=0$（平面应力），故 $\mathbf D=\mathrm{diag}(1,1,\tfrac12)$，$h=1$。

<div class="columns">
<div>

**① 梯度与 $\mathbf B_1$**
$$
\nabla N_1=(-1,-1),\quad\mathbf B_1=\begin{bmatrix}-1&0\\0&-1\\-1&-1\end{bmatrix}
$$
**② 对偶面积矢量**
$$
\int_{\Gamma_1}\mathbf n\,\mathrm d\Gamma=(\tfrac12,\tfrac12)=-A\nabla N_1
$$

</div>
<div>

**③ 通量路线**
$$
\mathbf K_{11}=-\mathsf N(\tfrac12,\tfrac12)\,\mathbf D\mathbf B_1=\begin{bmatrix}0.75&0.25\\0.25&0.75\end{bmatrix}
$$
**④ 有限元路线**
$$
A\,\mathbf B_1^{\mathrm T}\mathbf D\mathbf B_1=\tfrac12\begin{bmatrix}1.5&0.5\\0.5&1.5\end{bmatrix}
$$

<div class="box">

两条路线逐个系数相同。程序单元测试可以直接用这个例子。

</div>
</div>
</div>

---

## A18. 四边形：需要面积分点，矩阵可能不对称（教材4.3.4）

- $\mathbf B_b$ 随位置变化：沿"边中点—单元中心—边中点"两段取积分点（中点或两点 Gauss），梯度用 (5.179)。
- 相邻两节点**共用**同一段对偶面、法向相反 → 面力大小相等方向相反，局部守恒直接成立。
- 即使规则矩形，系数也与 $Q_1$ 有限元不同；畸变四边形上 $\mathbf K^e_{ab}\ne(\mathbf K^e_{ba})^{\mathrm T}$。

| Cook 膜网格 | FVM 矩阵非对称度 | FEM 矩阵非对称度 |
|---|---:|---:|
| `8×8` Q4 | $1.85\times10^{-2}$ | $7.07\times10^{-17}$ |
| `64×64` Q4 | $2.40\times10^{-3}$ | $1.77\times10^{-16}$ |
| `32×32` 三角形 | $3.02\times10^{-15}$ | $8.09\times10^{-17}$ |

<div class="warm">

Q4 中位对偶**不能默认用 CG**：用直接解或 BiCGStab / GMRES。本项目默认 `bcgs+ilu`，小问题用 `lu`。

</div>

---

## A19. 热载荷必须走同一组对偶面（教材4.3.4）

热应变：平面应力 $[\alpha_T\Delta T,\alpha_T\Delta T,0]^{\mathrm T}$，平面应变再乘 $(1+\nu)$；两者都有 $\mathbf D\boldsymbol\varepsilon_{\mathrm{th}}=\beta_{\mathrm{th}}\Delta T[1,1,0]^{\mathrm T}=\boldsymbol\sigma_{\mathrm{th}}$。把 $\boldsymbol\sigma_v=\mathbf D\mathbf B_e\mathbf d_e-\boldsymbol\sigma_{\mathrm{th}}$ 代入 (5.190)：

$$
\mathbf F_{\mathrm{th},a}=-h\sum_{e\in\mathcal E_a}\int_{\Gamma_{a,e}}\mathsf N(\mathbf n)\,\boldsymbol\sigma_{\mathrm{th}}\,\mathrm d\Gamma\tag{5.196b}
$$

**均匀升温的自由体为什么零应力？**

| 节点 | 几何事实 | 结果 |
|---|---|---|
| 内部节点 | 对偶面自身闭合 $\sum\int\mathbf n=0$ | $\mathbf F_{\mathrm{th},a}=0$ |
| 自由边界节点 | 对偶面 + 外边界才闭合 | $\mathbf F_{\mathrm{th},a}=+h\int_{\Gamma_{\mathrm{ext}}}\mathsf N\boldsymbol\sigma_{\mathrm{th}}$ |

<div class="box">

边界节点上的"膨胀力"恰好让 $\boldsymbol\varepsilon=\boldsymbol\varepsilon_{\mathrm{th}}$、$\boldsymbol\sigma=0$ 平衡。载荷与内力用不同几何时，这个抵消会失败。

</div>

---

## A20. 节点平衡与整体系统（教材4.3.5）

$$
\mathbf F_a=\int_{\Omega_a}\mathbf b\,\mathrm d\Omega+\int_{\Gamma_{a,t}}\overline{\mathbf t}\,\mathrm d\Gamma,\qquad m_a\ddot{\mathbf u}_a+\sum_{e\in\mathcal E_a}\sum_b\mathbf K^e_{ab}\mathbf u_b=\mathbf F_a\tag{5.197–5.198}
$$

按 $[u_{1x},u_{1y},u_{2x},\dots]$ 排列：

$$
\boxed{\mathbf M\ddot{\mathbf d}+\mathbf K\mathbf d=\mathbf F(t)}\qquad\text{静力：}\ \mathbf K\mathbf d=\mathbf F\tag{5.199, 5.201}
$$

<div class="columns">
<div class="warm">

**符号约定**：部分文献写 $\mathbf M\ddot{\mathbf U}=\mathbf K_{\mathrm{rhs}}\mathbf U+\mathbf F$，则 $\mathbf K_{\mathrm{rhs}}=-\mathbf K$ (5.200)。漏掉负号等于把内力反号。

</div>
<div class="box">

CST 离散在约束刚体模态后 $\mathbf K$ 对称正定；畸变 Q4 可能非对称。无论如何：刚体位移不产生内力、常应变分片通过、整体力平衡。

</div>
</div>

---

## A21. 三维控制体与集中质量（教材4.4.1）

- 控制体由单元中心、面中心、边中点连接形成；面由三角形或四边形面片组成。
- 规则剖分：四面体每节点 $V_e/4$，规则六面体 $V_e/8$。
- **扭曲六面体或非标准剖分**：直接算多面体体积，并检查节点贡献之和等于单元体积。

多面体分解为定向四面体：

$$
V=\tfrac16(\mathbf x_1-\mathbf x_0)\cdot\left[(\mathbf x_2-\mathbf x_0)\times(\mathbf x_3-\mathbf x_0)\right]\tag{5.202}
$$

<div class="warm">

用有符号体积求和时，全部面片必须取一致的外法向；方向混乱会导致体积相互抵消。

</div>

---

## A22. 三维面力通量、面积向量与曲面积分（教材4.4.2—4.4.3）

$$
\mathsf N_3(\mathbf n)=\begin{bmatrix}n_x&0&0&n_y&0&n_z\\0&n_y&0&n_x&n_z&0\\0&0&n_z&0&n_y&n_x\end{bmatrix}\tag{5.204}
$$

$$
\boxed{\mathbf K^e_{ab}=-\int_{S_{a,e}}\mathsf N_3(\mathbf n)\,\mathbf D\,\mathbf B_b\,\mathrm dS}\tag{5.205}
$$

$$
\mathbf A_f=\tfrac12\sum_{i=1}^{n_f}\mathbf x_i\times\mathbf x_{i+1}\quad(\text{平面多边形}),\qquad \sum_f\mathbf A_f=\mathbf 0\tag{5.206}
$$

$$
\int_{S_{a,e}}\phi\,\mathrm dS\approx\sum_qw_q\phi_q\tag{5.207}
$$

<div class="small">

二维与三维的装配逻辑完全相同，只换应力维数、面力矩阵和边界测度。曲面六面体应从参数映射求切向量和法向量。配套求解器目前实现二维。

</div>

---

## A23. 低阶单元的精度限制（教材4.4.4）

| 现象 | 原因 | 典型场景 |
|---|---|---|
| 弯曲偏硬 | 常应变单元无法表示线性弯曲应变 | 粗三角形、四面体网格 |
| 剪切锁定 | 双线性单元产生寄生剪应变 | 细长梁、薄板弯曲 |
| 体积锁定 | $\nu\to0.5$ 时不可压约束过多 | 橡胶、软组织、塑性 |
| 沙漏模式 | 减缩积分引入零能模式 | 显式动力 |

<div class="warm">

"刚度矩阵有正确的刚体零空间"只是必要条件。还要查：有无多余零能模式、常应变能否复现、是否锁定、网格加密后位移/反力/应力是否稳定。近不可压问题要换格式（混合插值、选择性积分），**提高线性求解精度没有用**。

</div>

---

## A24. 体积锁定的实测：Cook 膜 $\nu=0.4999$（补充实验）

![w:980](assets/elastic-cook-locking.svg)

<div class="small">

平面应变、同一几何。Q4 中位对偶从 64 单元到 4096 单元只由 6.25 增至 11.91 mm（FEM：7.64 → 14.39），**远未收敛**；交错对角线三角形在 2048 单元已达 26.65 mm。

</div>

<div class="warm small">

中位对偶有限体积法**不能**自动避免锁定。本项目尚未实现混合、选择性减缩积分或 B-bar 格式。

</div>

---

## A25. 位移边界与刚体模态（教材4.5.1）

指定位移为 Dirichlet 条件，最干净的处理是**消去**：

$$
\sum_{j\in\mathcal F}K_{ij}d_j=F_i-\sum_{j\in\mathcal D}K_{ij}\bar d_j,\qquad i\in\mathcal F\tag{5.208}
$$

比"对角元置大数"条件数好，也便于准确算反力。

| 维数 | 刚体模态 | 合理约束示例 |
|---|---|---|
| 二维 | 2 平移 + 1 转动 | 一个点固定 $u_x,u_y$，另一个点固定一个分量 |
| 三维 | 3 平移 + 3 转动 | 按 3-2-1 规则固定六个分量 |

<div class="warm">

约束不足：矩阵奇异（迭代求解器表现为"不收敛"，容易误判为网格问题）。约束过度：产生虚假反力。

</div>

---

## A26. 面力、压力、体力与热载荷（教材4.5.2）

$$
\mathbf F_{t,a}=\int_{\Gamma_{a,t}}\overline{\mathbf t}\,\mathrm d\Gamma\tag{5.209}
$$

- 压力：$\overline{\mathbf t}=-p\,\mathbf n$，$\mathbf n$ 是**结构**外法向。按"压力指向结构内部"核对符号。
- 沿真实边界段积分，每条边界边只计一次；线性分布面力不要简单对半平均。
- 体力：$\mathbf b_e$ 单元内为常数时，节点 $a$ 得到 $\mathbf b_e\lvert\Omega_{a,e}\rvert$。
- 热载荷两种写法等价（本构中扣热应变 / 整理成节点载荷），**只能算一次**。

<div class="box">

实现细节：抛物线端剪力用 2 点 Gauss 积分使合力与合力矩精确；耦合节点力以单位厚度传入，装配时乘 $h$。

</div>

---

## A27. 反力与整体平衡检查（教材4.5.3）

用**未施加约束修改**的整体方程计算残差：

$$
\mathbf R=\mathbf F-\mathbf M\ddot{\mathbf d}-\mathbf C\dot{\mathbf d}-\mathbf K\mathbf d\tag{5.210}
$$

- 自由自由度：$\mathbf R\approx0$，是求解精度检查。
- 约束自由度：$\mathbf R$ 给出支座反力（输出时说明正方向约定）。
- 静力：全部外载荷 + 反力之和为零，**合力矩也为零**。

| 能发现的错误 | 现象 |
|---|---|
| 漏掉一段边界、重复装配 | 合力对不上设计值 |
| 压力法向取反 | 反力与载荷同号 |
| 约束施错节点 | 力矩不平衡 |

<div class="box">

现有结构算例的整体力平衡均 $\le1.60\times10^{-11}$。**云图光滑不能证明力平衡正确。**

</div>

---

## A28. 静力求解器的选择（教材4.6.1）

| 系统性质 | 可用方法 |
|---|---|
| 对称正定（如约束后的 CST） | CG + 预条件、稀疏 Cholesky |
| 一般非对称（畸变 Q4 中位对偶） | GMRES、BiCGStab、稀疏 LU |
| 同一矩阵多次求解 | 直接分解一次、反复回代 |

非线性（材料、接触、大变形）时按"内力减外力"定义残差 $\mathbf R_{\mathrm{nl}}=\mathbf f_{\mathrm{int}}(\mathbf d)-\mathbf F=-\mathbf R$，做 Newton 迭代：

$$
\mathbf K_T^{(k)}\Delta\mathbf d^{(k)}=-\mathbf R_{\mathrm{nl}}^{(k)},\qquad\mathbf d^{(k+1)}=\mathbf d^{(k)}+\alpha_k\Delta\mathbf d^{(k)}\tag{5.211}
$$

<div class="warm">

大变形还需更新构形、换应力度量、加几何刚度；不能继续把小变形矩阵当常数用。当前代码**只做线性**分析。

</div>

---

## A29. Rayleigh 阻尼与初始加速度（教材4.6.2）

$$
\begin{gathered}\mathbf M\ddot{\mathbf d}+\mathbf C\dot{\mathbf d}+\mathbf K\mathbf d=\mathbf F(t),\qquad\mathbf C=\alpha_M\mathbf M+\beta_K\mathbf K\\\zeta_r=\tfrac12\Big(\frac{\alpha_M}{\omega_r}+\beta_K\omega_r\Big)\end{gathered}\tag{5.212–5.213}
$$

给定两个频率的阻尼比即可标定：

$$
\alpha_M=\frac{2\omega_1\omega_2(\zeta_1\omega_2-\zeta_2\omega_1)}{\omega_2^2-\omega_1^2},\qquad\beta_K=\frac{2(\zeta_2\omega_2-\zeta_1\omega_1)}{\omega_2^2-\omega_1^2}
$$

<div class="columns">
<div class="box">

$\alpha_M$ 主要压低频，$\beta_K$ 主要压高频。过大的 $\beta_K$ 严重限制显式时间步。

</div>
<div class="warm">

初始加速度由平衡求出：$\mathbf M\mathbf a_0=\mathbf F(0)-\mathbf C\mathbf v_0-\mathbf K\mathbf d_0$ (5.214)。直接置零等于施加一次虚假冲击。

</div>
</div>

---

## A30. Newmark ①：由两条假设解出新加速度（教材4.6.3）

$$
\mathbf d_{n+1}=\mathbf d_n+\Delta t\,\mathbf v_n+\Delta t^2\left[(\tfrac12-\beta)\mathbf a_n+\beta\mathbf a_{n+1}\right]\tag{5.215}
$$

$$
\mathbf v_{n+1}=\mathbf v_n+\Delta t\left[(1-\gamma)\mathbf a_n+\gamma\mathbf a_{n+1}\right]\tag{5.216}
$$

定义系数

$$
a_0=\tfrac1{\beta\Delta t^2},\ a_1=\tfrac\gamma{\beta\Delta t},\ a_2=\tfrac1{\beta\Delta t},\ a_3=\tfrac1{2\beta}-1,\ a_4=\tfrac\gamma\beta-1,\ a_5=\tfrac{\Delta t}2\Big(\tfrac\gamma\beta-2\Big)\tag{5.217}
$$

从 (5.215) 解出 $\mathbf a_{n+1}$，代入 (5.216)：

$$
\begin{gathered}\mathbf a_{n+1}=a_0(\mathbf d_{n+1}-\mathbf d_n)-a_2\mathbf v_n-a_3\mathbf a_n\\\mathbf v_{n+1}=a_1(\mathbf d_{n+1}-\mathbf d_n)-a_4\mathbf v_n-a_5\mathbf a_n\end{gathered}\tag{5.218–5.219}
$$

---

## A31. Newmark ②：有效刚度系统与稳定条件（教材4.6.3）

把 (5.218)、(5.219) 代入 $t_{n+1}$ 时刻平衡：

$$
\widehat{\mathbf K}\,\mathbf d_{n+1}=\widehat{\mathbf F}_{n+1},\qquad\widehat{\mathbf K}=\mathbf K+a_0\mathbf M+a_1\mathbf C\tag{5.220–5.221}
$$

$$
\widehat{\mathbf F}_{n+1}=\mathbf F_{n+1}+\mathbf M(a_0\mathbf d_n+a_2\mathbf v_n+a_3\mathbf a_n)+\mathbf C(a_1\mathbf d_n+a_4\mathbf v_n+a_5\mathbf a_n)\tag{5.222}
$$

$$
\text{线性无条件稳定：}\quad\gamma\ge\tfrac12,\qquad\beta\ge\tfrac14\left(\gamma+\tfrac12\right)^2\tag{5.223}
$$

<div class="columns">
<div class="box">

平均加速度法 $\beta=\tfrac14,\gamma=\tfrac12$：二阶、无数值耗散。$\Delta t$ 与约束不变时 $\widehat{\mathbf K}$ 只分解一次。

</div>
<div class="warm">

无条件稳定 ≠ 任意步长都准。$\gamma>\tfrac12$ 引入算法阻尼，能压高频噪声，也改变物理响应。

</div>
</div>

---

## A32. 一个时间步做什么（教材4.6.3）

| 顺序 | 操作 | 注意 |
|---|---|---|
| 1 | 取 $\mathbf d_n,\mathbf v_n,\mathbf a_n$ 与 $t_{n+1}$ 载荷 | 起步时 $\mathbf a_0$ 由平衡解出 |
| 2 | 计算 $a_0\dots a_5$，形成 $\widehat{\mathbf K},\widehat{\mathbf F}$ | $\Delta t$ 变了必须重装 |
| 3 | 施加新时刻位移边界 | 时变位移边界要同时处理速度、加速度 |
| 4 | 解 $\widehat{\mathbf K}\mathbf d_{n+1}=\widehat{\mathbf F}$ | |
| 5 | 更新 $\mathbf a_{n+1},\mathbf v_{n+1}$ | |
| 6 | 应变、应力、反力、界面量 | |
| 7 | 查动力平衡、能量、步长敏感性 | |

<div class="warm">

只在步末覆盖位移而不处理速度，会引入虚假动力误差。**耦合子迭代**中，每次重算结构步都要先回滚到同一个 $t_n$ 状态。

</div>

---

## A33. 稳态简谐响应与固有频率（教材4.6.4）

设 $\mathbf F=\Re(\widehat{\mathbf F}e^{\mathrm i\omega t})$、$\mathbf d=\Re(\widehat{\mathbf d}e^{\mathrm i\omega t})$：

$$
(-\omega^2\mathbf M+\mathrm i\omega\mathbf C+\mathbf K)\,\widehat{\mathbf d}=\widehat{\mathbf F}\tag{5.224}
$$

固有频率与模态：

$$
\mathbf K\boldsymbol\phi_r=\omega_r^2\mathbf M\boldsymbol\phi_r\tag{5.225}
$$

<div class="columns">
<div class="box">

每个频率解一次复系统。接近固有频率时响应放大；有阻尼时幅值有限，相位从同相经 $-\pi/2$ 走向反相。

</div>
<div class="warm">

集中质量对**高阶**频率的影响比低阶大：验证时比较多阶频率，不只看基频。

</div>
</div>

<div class="small">

配套代码用时域 Newmark 积分到稳态再做谐波拟合，没有单独实现复数频域求解器与特征值求解器。

</div>

---

## A34. 完整求解流程（教材4.7.1；耦合注意事项见4.6.5）

1. 读网格与材料，检查单元方向与畸变
2. 连接边中点、面中心、单元中心，构造节点控制体
3. 算形函数、雅可比与物理梯度
4. 由 $\mathbf B,\mathbf D$ 积分对偶面刚度块，分配控制体质量
5. 装配 $\mathbf M,\mathbf K$、体力与面力
6. 消去指定自由度，**保留原矩阵**用于反力
7. 静力 / Newmark / 频域求解
8. 恢复应变、应力、反力、应变能与界面运动
9. 验证：几何闭合、力平衡、网格与时间步收敛、解析解对照

<div class="box">

进入耦合后再加：面力作用反作用、位移与速度映射一致、同一时间层、附加质量时加强耦合；热应力与接触要进入**同一套残差**。

</div>

---

## A35. 分层验证策略（教材4.7.2）

| 层级 | 检查内容 |
|---|---|
| 几何与插值 | 子控制体面积和 = 单元面积；$\sum\mathbf A_s=0$；$\sum N_a=1$、$\sum\nabla N_a=0$；线性场精确插值 |
| 单元与分片 | 刚体平移/小转动零应力；常应变分片；单轴拉伸反映 $E,\nu$；纯弯纯剪查锁定 |
| 平衡与收敛 | 合力与合力矩；对称模型对照全模型；至少三套网格；时间步收敛；频率间隔能分辨共振峰 |

$$
\eta_R=\frac{\lVert\mathbf R\rVert_2}{F_{\mathrm{ref}}},\qquad\eta_d=\frac{\lVert\Delta\mathbf d\rVert_2}{d_{\mathrm{ref}}}\tag{5.226}
$$

<div class="box">

用**归一化**指标，载荷尺度改变时才可比。应力是位移梯度，收敛更慢、跨单元不连续，应单独判断。

</div>

---

## A36. 十个常见实现错误（教材4.7.3）

<div class="columns small">
<div>

1. 三角形面积取绝对值而节点方向不统一
2. $\nabla_{\mathbf x}N$ 写成 $\mathbf J^{-1}\nabla_{\boldsymbol\xi}N$
3. 工程剪应变与张量剪应变混用
4. 平面应力问题用了平面应变矩阵
5. 对偶面法向不统一或漏积面片

</div>
<div>

6. 把右端形式矩阵当正刚度（符号反）
7. 面力重复积分，或压力法向取流体侧
8. 静力未消除刚体模态，误判为网格问题
9. 初始加速度置零，或改步长后沿用旧矩阵
10. 只看云图，不查反力、能量与收敛

</div>
</div>

<div class="warm">

排查顺序建议：几何闭合 → 分片试验 → 整体力平衡 → 网格收敛 → 时间步收敛 → 复杂算例。前一步不过，不要往后走。

</div>

---


<!-- _class: divider -->
<!-- _paginate: false -->
<!-- _footer: "" -->

# Track B · 流—固—热耦合与结构热应力

## 教材第7章：统一观点 → ALE 与守恒映射 → 共轭传热与热应力 → 分区策略 → 验证

---

## B1. 耦合问题的统一写法（教材7.2）

$$
\mathbf R_m(\mathbf x_m,\mathbf x_{\setminus m})=\mathbf 0,\qquad m\in\{f,s,a,T,n\}\tag{6.1}
$$

| 耦合界面或重叠区域 | 正向传递 | 反向传递 | 必须保持 |
|---|---|---|---|
| 流 ↔ 固 | 压力和黏性总面力 | 界面位移、速度、加速度 | 总力、总力矩、虚功、无滑移与 GCL |
| 流 ↔ 固热 | 流体侧温度与传热导纳 | 固体侧温度与热流 | 温度/接触热阻关系、重叠段热流守恒 |
| 固热 → 结构 | 单元温度到节点温度 | 结构变形可同时更新两套网格 | 自由热膨胀无虚假应力 |
| 固 ↔ 声 | 法向加速度 | 声压扰动面力 | 力—加速度映射共轭（第8章） |
| 流 → 声 | 背景场与声源 | 通常忽略 | 时间层一致（第8章） |
| 中子 ↔ 热流 | 裂变热源 | 温度、密度、流速 | 总功率（第9章） |

<div class="box">

只"依次运行一次"不等于耦合求解。有双向反馈时，必须在同一稳态迭代或同一时间步内反复交换数据，直到耦合残差满足要求。

</div>

---

## B2. 单向、松、紧、整体（教材7.2.1 与 7.7.3）

| 方式 | 时间层内做什么 | 适用与风险 |
|---|---|---|
| 单向 | 只沿一个方向传递 | 反馈足够小；增加外迭代**不会**让它变成双向 |
| 双向松耦合（显式分区） | 每步交换一次或几次 | 便宜；时间滞后、界面能量误差、强耦合失稳 |
| 双向紧耦合（隐式分区） | 每步 Picard / quasi-Newton 子迭代到收敛 | 界面一致性好；需松弛与收敛控制 |
| 整体耦合 | 所有未知量一次求解 | 耦合一致；矩阵大、非对称、预条件困难 |

<div class="warm">

"紧耦合"描述**时间层内的一致性**，"整体耦合"描述**代数组织方式**，不是同义词。整体耦合也不保证总时间更短：要比较达到同一界面残差和物理精度的总成本。

</div>

---

## B3. 三类空间映射（教材7.2.2）

<div class="cols3">
<div class="card">

### 界面重叠段映射
非匹配的流固力与位移、固声压力与加速度、流固热温度与热流。

**要守住**：力和运动虚功共轭；热流在**每个重叠段**上平衡。

</div>
<div class="card">

### 共域单元→节点
固体导热的单元温度传给同区域结构节点。

**要守住**：热载荷与结构离散一致，边界值不被外推污染。

</div>
<div class="card">

### 重叠体守恒映射
流场背景量到声学网格；中子功率与热工温度在非匹配网格间传递。

**要守住**：热源保总功率，温度保体平均。

</div>
</div>

<div class="box">

根源：流体与固热多用**单元中心** FVM，结构与声学用**节点**对偶控制体，中子又可能用独立均匀化网格。

</div>

---

## B4. 统一求解流程与 Aitken 松弛（教材7.3）

<div class="c55">
<div>

```text
初始化各区域网格、物理场和历史变量
进入稳态外迭代或时间步 [tn, tn+1]
  保存需要回滚的 tn 状态
  耦合子迭代 k
    更新材料、截面、背景场、映射几何
    从同一 tn 状态回滚并推进各子域
    界面/重叠体上做守恒传递
    固定松弛或 Aitken 动态松弛
    检查子域残差、界面残差、全局守恒
  直到联合收敛
  接受新状态并输出诊断量
```

</div>
<div>

$$
\mathbf d^{(k+1)}=\mathbf d^{(k)}+\omega_k\mathbf r^{(k)}
$$

<div class="warm">

**"从同一个 $t_n$ 状态回滚"** 是瞬态子迭代最容易写错的一步：否则每迭代一次，结构就多走一个时间步。

</div>
<div class="box">

实现中限制 $\omega_k$ 上下限、处理小分母，必要时退回固定松弛。

</div>
</div>
</div>

---

## B5. 主要耦合路径与界面功率（教材7.7.1—7.7.2）

- **流 ↔ 结构**：压力和黏性面力 ↔ 界面位移和速度。
- **流 → 声**：背景流动决定对流、折射和部分声源。
- **结构 ↔ 声**：声压载荷 ↔ 结构法向加速度。
- **热效应**：流固界面交换温度和热流；结构温度产生热应变；流体温度反过来影响密度、黏度、声速。

界面条件分四类：**运动学连续、动力学平衡、几何守恒、功率一致**。结构外法向指向声学域时

$$
\mathcal P_{a\leftarrow s}=\int_\Gamma p'\,\dot{\mathbf u}_s\cdot\mathbf n_s\,\mathrm d\Gamma\tag{6.2}
$$

<div class="box">

结构从声场得到的功率应为 $-\mathcal P_{a\leftarrow s}$。映射不共轭时，即使总力误差很小，长时间计算也会凭空产生能量。模型简化的依据是**耦合强度与时间尺度**，而不是求解器有没有对应模块。

</div>

---

## B6. 多区域异构求解器：谁存在哪里（教材7.7.4）

| 区域 | 控制方程 | 离散格式 | 主未知量位置 | 模块 |
|---|---|---|---|---|
| 流体 | Navier–Stokes + 能量 | 单元中心 FVM（SIMPLE） | $\mathbf U,P,T_f$ 单元中心 | `SimpleSolver` + `EnergyModel` |
| 固体导热 | 瞬态/稳态热传导 | 单元中心 FVM | $T_s$ 单元中心 | `SolidHeatSolver` |
| 结构 | 线（热）弹性静力与动力 | 节点中位对偶 FVM | $\mathbf u,\dot{\mathbf u},\ddot{\mathbf u}$ 节点；应力在单元/对偶面 | `ElasticSolver` |
| 声学 | 含平均流波动方程 | 节点中位对偶 FVM | $p'$ 节点；背景场在单元 | `AcousticSolver` |

<div class="columns">
<div class="box">

每个区域有独立的非结构网格、物性、边界条件与求解器；区域之间只通过**显式定义的界面或体积映射**交换守恒量。

</div>
<div class="warm">

难点集中在两处：跨不同变量位置的**守恒映射**，以及分区迭代的**稳定性控制**。

</div>
</div>

---

## B7. 五类耦合各自的技术要点（教材7.7.4）

| 耦合 | 离散搭配 | 关键点 |
|---|---|---|
| 流—热（CHT） | 单元 ↔ 单元 | 界面温度与法向热流；要扛住任意 $k_s/k_f$ |
| 流—固（FSI） | 单元 ↔ 节点对偶 | $\mathbf t_{f\to s}=(P\mathbf I-\boldsymbol\tau)\mathbf n_f$ 按总力守恒投影到节点；位移速度反插驱动 ALE |
| 流—声 | 单元 → 节点对偶 | 背景量按体积/最近单元插值重构 $\mathsf A=\mathsf I-\mathbf M\otimes\mathbf M$；声源 $-\frac1{\rho_0c_0^2}\partial^2P/\partial t^2$ 或 Curle |
| 固—声 | 节点对偶 ↔ 节点对偶 | 载荷 $-p'\mathbf n_s$；Neumann $\partial p'/\partial n_a=\rho_0\ddot{\mathbf u}_s\cdot\mathbf n_s$ |
| 流—热—固（FTSI） | 三场 | CHT 得 $T_s$ → 节点温度 → $\mathbf F_{\mathrm{th}}+\mathbf F_f$ → 位移反馈两套网格 |

<div class="small">

五类共享同一协调器架构（统一区域配置、`InterfaceMapper`、状态保存/回滚、Aitken）。每个 `coupling_type` 是一种固定组合，不能任意拼接。

</div>

---

## B8. ALE 流体方程：网格也在动（教材7.8.1）

$$
\frac{\mathrm d}{\mathrm dt}\int_{V(t)}\rho\,\mathrm dV+\int_{\partial V(t)}\rho(\mathbf U-\mathbf U_g)\cdot\mathbf n\,\mathrm dS=0\tag{6.29}
$$

$$
\frac{\mathrm d}{\mathrm dt}\int_{V(t)}\rho\mathbf U\,\mathrm dV+\int_{\partial V(t)}\rho\mathbf U(\mathbf U-\mathbf U_g)\cdot\mathbf n\,\mathrm dS=\int_{\partial V(t)}(-p\mathbf I+\boldsymbol\tau)\mathbf n\,\mathrm dS+\int_{V(t)}\rho\mathbf b\,\mathrm dV\tag{6.30}
$$

<div class="columns">
<div class="box">

直观理解：控制体边界在走，穿过边界的物质量取决于**相对速度** $\mathbf U-\mathbf U_g$。

</div>
<div class="warm">

网格速度只改变对流通量，**不要**加进物理速度边界条件。时间项里 $V_P^{n+1}$ 与 $V_P^n$ 都要保留。

</div>
</div>

---

## B9. 几何守恒定律 GCL（教材7.8.2）

均匀流在任意网格运动下应保持不变，要求

$$
\frac{V_P^{n+1}-V_P^n}{\Delta t}=\sum_{f\in\mathcal F_P}\frac{\delta V_f^{n+1}}{\Delta t}\tag{6.31}
$$

$\delta V_f^{n+1}$：面 $f$ 在一步内**扫过的体积**。

<div class="columns">
<div class="box">

**为什么**：把 $\mathbf U=\text{常数}$、$\rho=\text{常数}$ 代入 (6.29)，只有"体积变化 = 各面扫过体积之和"时，质量方程才恒成立。

</div>
<div class="warm">

**不要**用某时刻的网格速度乘面积代替扫过体积。网格更新与时间积分不同步，即使位移很小也会产生虚假质量源和压力振荡。

</div>
</div>

<div class="small">

二维扫过面积与 BDF2 网格通量见第8章式 (8.49)、(8.50)。**自由流保持试验是动网格程序的必检项。**

</div>

---

## B10. 结构方程与流固界面条件（教材7.8.3）

$$
\mathbf M_s\ddot{\mathbf d}+\mathbf C_s\dot{\mathbf d}+\mathbf K_s\mathbf d=\mathbf F_s^{\mathrm{other}}+\mathbf F_{f\to s}\tag{6.32}
$$

$$
\mathbf x_g=\mathbf x_{g,0}+\mathbf d_\Gamma,\qquad\mathbf U_f=\dot{\mathbf d}_\Gamma\qquad\text{在 }\Gamma_{fs}\tag{6.33}
$$

$$
\boldsymbol\sigma_f\mathbf n_f+\boldsymbol\sigma_s\mathbf n_s=\mathbf 0,\qquad\boldsymbol\sigma_f=-p\mathbf I+\boldsymbol\tau,\qquad\mathbf n_s=-\mathbf n_f\tag{6.34}
$$

<div class="columns">
<div class="box">

无滑移连切向速度也连续；无黏/滑移模型通常只约束法向。载荷由**总 Cauchy 应力**积分，不能丢掉重要的黏性面力。

</div>
<div class="warm">

若同时做流声分解，总法向压力是 $P+p'$，但平均预载与声学扰动载荷**不能重复计算**。非线性结构把 $\mathbf K_s\mathbf d$ 换成 $\mathbf f_{\mathrm{int}}(\mathbf d)$。

</div>
</div>

---

## B11. 封闭不可压流体域：面积必须守恒（教材7.8.3）

所有边界都给定速度（顶盖方腔、充液容器）时，对 $\nabla\cdot\mathbf U=0$ 全域积分：

$$
\oint_{\partial\Omega_f}\mathbf U\cdot\mathbf n_f\,\mathrm dS=0\;\Longrightarrow\;|\Omega_f(\mathbf d)|=|\Omega_f(\mathbf 0)|\tag{6.34a}
$$

同时压力只确定到一个常数：$P=\hat P+p_0$，**$p_0$ 由结构决定**，它是面积约束的拉格朗日乘子：

$$
\mathbf K_{\mathrm{eff}}\mathbf d=\mathbf F_{\mathrm{eff}}(\hat P,\boldsymbol\tau)+p_0\,\mathbf g_0,\qquad\mathbf g^{\mathrm T}\big(\mathbf d-\mathbf d^{(k)}\big)=|\Omega_f(\mathbf 0)|-|\Omega_f(\mathbf d^{(k)})|\tag{6.34b}
$$

<div class="small">

$\mathbf g_0$：单位压力映射成的结构节点力；$\mathbf g=\mathbf H_{f\leftarrow s}^{\mathrm T}\mathbf g_f$：流体面积对结构节点位移的导数，$\mathbf g_{f,a}=\sum_{f\ni a}\tfrac12A_f\mathbf n_f$。

</div>

---

## B12. 两次线性求解消去标量约束（教材7.8.3）

$$
\begin{gathered}\mathbf K_{\mathrm{eff}}\hat{\mathbf d}=\mathbf F_{\mathrm{eff}},\quad\mathbf K_{\mathrm{eff}}\mathbf z=\mathbf g_0,\quad\mathbf d=\hat{\mathbf d}+p_0\mathbf z\\p_0=\frac{\mathbf g^{\mathrm T}(\mathbf d^{(k)}-\hat{\mathbf d})+|\Omega_f(\mathbf 0)|-|\Omega_f(\mathbf d^{(k)})|}{\mathbf g^{\mathrm T}\mathbf z}\end{gathered}\tag{6.34c}
$$

<div class="columns">
<div>

- $\mathbf K_{\mathrm{eff}}$ 是静力刚度或 Newmark 有效矩阵，**同一矩阵两个右端项**。
- 动力计算中速度、加速度要由约束后的 $\mathbf d$ 按 Newmark 更新。
- 耦合收敛时 $\mathbf d=\mathbf d^{(k)}$，右端归零，面积精确守恒。
- 有固定压力出口的开放域**不需要**该约束。

</div>
<div>

<div class="box">

实现：`ClosedVolumeConstraint`（`CouplingSchemes.hpp`）自动识别"不可压且无固定压力边界"；`ElasticSolver::setVolumeConstraint()` 求解。稳态、瞬态 FSI 和 FTSI 共用。

</div>
<div class="small">

这是分区算法处理纯 Dirichlet 流体域的"不可压缩困境"（Küttler、Förster、Wall，2006）。

</div>
</div>
</div>

---

## B13. 这个约束是怎样被发现缺失的（项目实录）

<div class="columns">
<div>

修复前的弹性底腔算例，**所有常规检查都通过了**：

| 检查 | 结果 |
|---|---|
| 耦合位移残差 | $4\times10^{-7}$ |
| 界面总力差 | $0$ |
| 步均 Aitken | 7.8 步，全部收敛 |

可是底板整体下沉，净面积变化 $-3.47\times10^{-4}\ \mathrm{m}^2$。

</div>
<div>

**原因**：SIMPLE 固定了 0 号单元的压力修正，等于丢掉了该单元的连续性方程。

- 0 号单元质量不平衡 $4.0\times10^{-5}$，其余单元为零；
- 压力水平是任意的，结构却把它当真实载荷。

<div class="warm">

残差小只说明"迭代停了"，不说明"守恒了"。**要单独检查整体不变量。**

</div>
</div>
</div>

---

## B14. 修复前后对比（项目实录）

![w:800](assets/fsi-cavity-volume-fix.svg)

| 指标 | 修复前 | 修复后 |
|---|---:|---:|
| 流体面积误差 | $3.5\times10^{-4}\ \mathrm{m}^2$ | $3\times10^{-15}\ \mathrm{m}^2$ |
| 单元最大质量不平衡 | $4.0\times10^{-5}$ | $2\times10^{-13}$ |
| 底板最大位移（峰值 / 末步） | $0.703/0.702\ \mathrm{mm}$ | $0.415/0.210\ \mathrm{mm}$ |
| 步均 Aitken 步数 | 7.8 | 5.8 |

<div class="box small">

固化为自动判据：封闭域面积误差 $<10^{-8}$、单元质量不平衡 $<10^{-8}$；单元测试：封闭结构受均匀外压 $P$ 时必须得到 $p_0=P$ 且 $\mathbf d=0$。

</div>

---

## B15. 非匹配界面映射①：重叠段（教材7.8.4）

对每条结构边 $e_i$（端点 $a_{i,0},a_{i,1}$）：筛选**法向对置**（$\mathbf n_{f,j}\cdot\mathbf n_{s,i}<0$）且间距在容差内的流体边 $f_j$，把端点投影到 $e_i$ 的参数坐标 $\xi\in[0,1]$：

$$
L_{ij}=A_{s,i}\max(0,\xi_{ij}^+-\xi_{ij}^-),\quad\xi_{ij}=\tfrac12(\xi_{ij}^-+\xi_{ij}^+),\quad\tilde L_{ij}=A_{f,j}\frac{L_{ij}}{\sum_{i'}L_{i'j}}\tag{6.35a}
$$

$$
\mathbf F_{s,a}=\sum_{e_i\ni a}\sum_j\tilde L_{ij}\,h\,N_a(\xi_{ij})\,\mathbf t_{f\to s,j},\qquad N_0=1-\xi,\ N_1=\xi\tag{6.35b}
$$

<div class="columns">
<div class="box">

法向判据能区分薄板的**迎风面与背风面**，避免跨面误映射。

</div>
<div class="box">

曲线界面投影长度之和未必等于 $A_{f,j}$，所以按流体边归一化为 $\tilde L_{ij}$。

</div>
</div>

---

## B16. 非匹配界面映射②：守恒性与运动插值（教材7.8.4）

$$
\sum_a\mathbf F_{s,a}=\int_\Gamma\mathbf t\,\mathrm d\Gamma,\qquad\sum_a\mathbf x_a\times\mathbf F_{s,a}=\int_\Gamma\mathbf x\times\mathbf t\,\mathrm d\Gamma,\qquad\sum_a\mathbf d_a\cdot\mathbf F_{s,a}=\int_\Gamma\mathbf d\cdot\mathbf t\,\mathrm d\Gamma\tag{6.35c}
$$

| 守恒量 | 成立条件 |
|---|---|
| 总力 | 任意非匹配网格上**精确**（$N_0+N_1=1$） |
| 总力矩、虚功 | 两侧界面几何重合时精确；不同折线逼近曲线时近似 |

运动插值（节点 → 面心，位移、速度、加速度同一套权重）：

$$
\mathbf d_{f,j}=(1-\xi)\,\mathbf d_{a_{i,0}}+\xi\,\mathbf d_{a_{i,1}}\tag{6.35d}
$$

<div class="box small">

理想的虚功共轭是 $\mathbf F_s=\mathbf H_{f\leftarrow s}^{\mathrm T}\mathbf F_f$：匹配或嵌套网格时精确成立；流体边跨过结构节点时有 $O(h^2)$ 差别。单元测试验证 $(\mathbf H^{\mathrm T}\mathbf g)\cdot\mathbf d=\mathbf g\cdot(\mathbf H\mathbf d)$ 到 $<10^{-12}$。

</div>

---

## B17. 手算一遍：两条流体边对一条结构边

结构边 $\xi\in[0,1]$（长 1，$h=1$），流体边 1 覆盖 $[0,0.3]$、面力 $10$；流体边 2 覆盖 $[0.3,1]$、面力 $20$。

| 重叠段 | $L_{ij}$ | $\xi_{ij}$ | $N_0,\ N_1$ | 给节点0 | 给节点1 |
|---|---:|---:|---|---:|---:|
| 流体边1 | 0.3 | 0.15 | 0.85, 0.15 | $0.3\times0.85\times10=2.55$ | $0.45$ |
| 流体边2 | 0.7 | 0.65 | 0.35, 0.65 | $0.7\times0.35\times20=4.90$ | $9.10$ |
| 合计 | 1.0 | | | **7.45** | **9.55** |

<div class="columns">
<div class="box">

**总力**：$7.45+9.55=17=0.3\times10+0.7\times20$ ✓
**对节点0的力矩**：$9.55\times1=\int x\,t\,\mathrm dx=0.45+9.10$ ✓

</div>
<div class="box">

**虚功**：流体侧力 $(3,14)$、面心位移 $(0.85d_0+0.15d_1,\ 0.35d_0+0.65d_1)$，点积 $=7.45d_0+9.55d_1$ ✓ 即 $\mathbf F_s=\mathbf H^{\mathrm T}\mathbf F_f$

</div>
</div>

---

## B18. 体积传递与动网格方法（教材7.8.4—7.8.5）

**体积传递**：共网格时按面积/反距离加权 $T_a=\dfrac{\sum w_{a,e}T_e}{\sum w_{a,e}}$，并在边界节点融合界面值；异网格用最近邻或反距离加权。

| 动网格方法 | 优点 | 主要限制 |
|---|---|---|
| 弹簧类比 $\mathbf K_g\Delta\mathbf X=\mathbf B_g$ | 简单、快 | 大变形易畸变 |
| 扩散光顺 $\nabla\cdot(D_g\nabla\mathbf X_g)=0$ | 稳健、可控边界层 | 极大变形仍会失败 |
| 网格重构 | 可处理较大变形 | 成本高、插值误差 |
| 层铺法 | 法向活塞运动效率高 | 运动形式有限 |
| 浸没边界 / 重叠网格 | 大位移、多体 | 近壁精度与守恒处理复杂 |

<div class="warm small">

每次更新后检查**负体积、扭曲和 GCL**，不能只看界面位置。大滑动或接触问题不能假设节点一一对应。

</div>

---

## B19. 能量方程：流体与固体（教材7.9.1）

<div class="columns small">
<div>

流体（焓形式，ALE 相对通量）
$$
\frac{\partial(\rho h)}{\partial t}+\nabla\cdot[\rho(\mathbf U-\mathbf U_g)h]=\nabla\cdot(k_f\nabla T)+\dot q_f\tag{6.36}
$$

</div>
<div>

固体（纯导热）
$$
\rho_sc_{p,s}\frac{\partial T_s}{\partial t}=\nabla\cdot(k_s\nabla T_s)+Q_s\tag{6.37}
$$

</div>
</div>

理想热接触界面：温度连续、热流守恒

$$
T_f=T_s,\qquad-k_f\frac{\partial T_f}{\partial n}=-k_s\frac{\partial T_s}{\partial n}\quad\text{在 }\Gamma_{fs}\tag{6.38}
$$

<div class="warm">

(6.38) 两侧使用**同一个**界面法向；若各用自己的外法向，应写 $\mathbf q_f\cdot\mathbf n_f+\mathbf q_s\cdot\mathbf n_s=0$。接触热阻 $R_c$ 时 $q=(T_f-T_s)/R_c$，温度不连续。可压缩流还要保留压力功、黏性耗散。

</div>

---

## B20. 朴素 Dirichlet–Neumann 迭代为什么会发散（教材7.9.2）

流体给温度求热流，固体按热流返回温度。第一层单元中心到界面距离 $\delta_f,\delta_s$，定义 $h_f=k_f/\delta_f$，$h_s=k_s/\delta_s$。

<div class="columns">
<div class="card">

### 低频（整体一维稳态）
厚度 $L_f,L_s$ 的双层导热
$$
\rho_{\mathrm{DN,steady}}=\frac{k_f/L_f}{k_s/L_s}
$$

</div>
<div class="card">

### 高频（第一层网格尺度）
$$
\rho_{\mathrm{DN,local}}=\left|\frac{h_f}{h_s}\right|=\frac{k_f/\delta_f}{k_s/\delta_s}\tag{6.38a}
$$

</div>
</div>

<div class="warm">

放大因子 $>1$ 就发散；交换角色则变成倒数。金属壁配空气（$k_s/k_f\sim10^3$）、绝热层配液态金属（$\sim10^{-2}$）或高度非均匀边界层网格下，会剧烈振荡。

</div>

---

## B21. 串联热阻：一步得到界面温度（教材7.9.2）

界面两侧是两段半单元热阻串联，一次解出热流和温度：

$$
h_{\mathrm{eff}}=\Big(\tfrac1{h_f}+\tfrac1{h_s}+R_c\Big)^{-1},\qquad q=h_{\mathrm{eff}}(\widetilde T_f-\widetilde T_s),\qquad\text{匹配且 }R_c=0:\;T_\Gamma=\frac{h_f\widetilde T_f+h_s\widetilde T_s}{h_f+h_s}
$$

非正交或变形网格上，先扣除显式非正交偏移，得到**等效正交单元温度**：

$$
\widetilde T_P=T_P-\frac{\delta_f}{A_f}(\mathbf H_f\cdot\nabla T_P),\qquad h_f=\frac{k_{\mathrm{eff},f}}{\delta_f}
$$

<div class="box">

直观理解：$T_\Gamma$ 是两侧温度按"导热能力"加权的平均，永远落在二者之间。权重 $0<h_f/(h_f+h_s)<1$ 对任何导热系数比都成立，因此**无条件收缩**。

</div>

---

## B22. 手算一遍：匹配 CHT 算例的界面温度

流体 $k_f=1$、固体 $k_s=4$，各 10 层、厚 $0.5$：$\delta_f=\delta_s=0.025$ → $h_f=40$，$h_s=160$。精确解在相邻单元中心给出 $\widetilde T_f=376$，$\widetilde T_s=381$。

<div class="columns">
<div class="card">

### 界面温度
$$
T_\Gamma=\frac{40\times376+160\times381}{200}=380\ \mathrm K
$$

</div>
<div class="card">

### 界面热流（固→流）
$$
q=\Big(\tfrac1{40}+\tfrac1{160}\Big)^{-1}(381-376)=160\ \mathrm{W/m^2}
$$

</div>
</div>

<div class="box">

与解析解 $T_\Gamma=380$ K、$q''=160$ W/m² 一致；整段 $4$ m 的总换热量 $Q=640$ W。同一问题的整体稳态 DN 因子 $\rho=(1/0.5)/(4/0.5)=0.25$（收敛），交换角色则为 $4$（发散）。

</div>

---

## B23. 重叠段上的守恒调和热导（教材7.9.2）

每个重叠子段单独做热平衡：

$$
h_{\mathrm{eff},ij}=\Big(\tfrac1{h_{f,j}}+\tfrac1{h_{s,i}}+R_c\Big)^{-1},\qquad q_{ij}=h_{\mathrm{eff},ij}(\widetilde T_{f,j}-\widetilde T_{s,i})\tag{6.38b}
$$

再按重叠长度反算两侧面温度：

$$
T_{\Gamma,f,j}=\widetilde T_{f,j}-\frac{\sum_iL_{ij}q_{ij}}{h_{f,j}A_{f,j}},\qquad T_{\Gamma,s,i}=\widetilde T_{s,i}+\frac{\sum_jL_{ij}q_{ij}}{h_{s,i}A_{s,i}}\tag{6.38c}
$$

回代即得**机器精度守恒**：

$$
\sum_jA_{f,j}h_{f,j}(\widetilde T_{f,j}-T_{\Gamma,f,j})=\sum_{i,j}L_{ij}q_{ij}=\sum_iA_{s,i}h_{s,i}(T_{\Gamma,s,i}-\widetilde T_{s,i})
$$

<div class="warm small">

先把 $T_s,h_s$ 平均再代入 $T_\Gamma$ 的朴素公式，在非匹配面上会引入 $O(1\%)$ 的非线性平均误差。实现：`InterfaceMapper::computeConservativeChtTemperatures()`。

</div>

---

## B24. 热应变与热应力（教材7.9.3）

$$
\boldsymbol\varepsilon_{\mathrm{th}}=\alpha_T(T-T_{\mathrm{ref}})\mathbf I,\qquad\boldsymbol\sigma=\mathsf C:(\boldsymbol\varepsilon-\boldsymbol\varepsilon_{\mathrm{th}}-\boldsymbol\varepsilon_0)\tag{6.39–6.40}
$$

$$
\beta_{\mathrm{th}}=\begin{cases}E\alpha_T/(1-\nu)&\text{平面应力}\\E\alpha_T/(1-2\nu)&\text{平面应变}\end{cases},\qquad\boldsymbol\sigma_{\mathrm{th}}=\beta_{\mathrm{th}}(T-T_{\mathrm{ref}})\,[1,1,0]^{\mathrm T}\tag{6.40a}
$$

$$
\mathbf M_s\ddot{\mathbf d}+\mathbf C_s\dot{\mathbf d}+\mathbf K_s\mathbf d=\mathbf F_f+\mathbf F_a+\mathbf F_{\mathrm{th}}+\mathbf F_s^{\mathrm{other}}\tag{6.41}
$$

<div class="box">

直观理解：热应变是材料"想要的尺寸变化"。让它自由发生就没有应力；被约束或温度不相容时，差额 $\boldsymbol\varepsilon-\boldsymbol\varepsilon_{\mathrm{th}}$ 才变成应力。

</div>

---

## B25. 热载荷的离散（教材7.9.3）

<div class="columns">
<div class="card">

### 中位对偶有限体积
$$
\boxed{\mathbf F_{\mathrm{th},a}=-\sum_{e\in\mathcal E_a}\int_{\Gamma_{a,e}}\mathsf N(\mathbf n)\,\boldsymbol\sigma_{\mathrm{th}}\,\mathrm d\Gamma}\tag{6.42}
$$

</div>
<div class="card">

### 有限元对照
$$
\mathbf F^{\mathrm{FEM}}_{\mathrm{th},a}=\sum_{e\in\mathcal E_a}\int_{\Omega_e}\mathbf B_a^{\mathrm T}\,\boldsymbol\sigma_{\mathrm{th}}\,\mathrm d\Omega
$$

</div>
</div>

**关键性质**：闭合对偶控制体 $\sum\mathbf A_s=\mathbf 0$，所以均匀温度场下无约束结构的自由膨胀**机器精度内零虚假应力**。

<div class="warm">

出现非零应力时先查：$T_{\mathrm{ref}}$、边界约束、热载荷和内力是否用同一套几何、热应力有没有被算两次、平面应力/应变是否选错。

</div>

---

## B26. 流—热—固（FTSI）一个外迭代做什么（教材7.9.3）

| 步 | 求解器 | 做什么 |
|---|---|---|
| 1 | `SimpleSolver` + `EnergyModel` | 解 $(\mathbf U,P,T_f)$；给出 $\mathbf t_{f\to s}$、$\widetilde T_f$、$h_f$ |
| 2 | `SolidHeatSolver` | 按 (6.38b—c) 做守恒共轭传热，得 $T_s$ |
| 3 | 映射 | $T_s$ → 结构节点（网格重合时 `nodalTemperature()` 融合边界温度；否则加权插值）；面力按 (6.35b) |
| 4 | `ElasticSolver` | 组装 (6.42) + 流体力；$\boldsymbol\sigma=\mathbf D\boldsymbol\varepsilon-\boldsymbol\sigma_{\mathrm{th}}$ |
| 5 | 网格 | 松弛后的位移**同时变形流体网格和固体导热网格**，刷新 `flowToHeat` 映射 |

<div class="box">

重复 1—5，直到流、热、固三类界面残差同时收敛。只让温度场或只让位移场收敛都不够。

</div>

---

## B27. 分区求解策略比较（教材7.10.1）

<div class="c55">
<div class="small">

| 策略 | 时间层内数据交换 | 优点 | 主要风险或成本 |
|---|---|---|---|
| 单向耦合 | 单方向一次 | 成本低、稳定 | 无法描述反馈 |
| 双向松耦合 | 每步少量交换 | 复用独立求解器 | 时间滞后、能量误差、失稳 |
| 双向紧耦合 | 每步多次 Picard / quasi-Newton | 界面一致，适合强耦合 | 单步成本高 |
| 整体耦合 | 同步求解 | 无分区外迭代 | 矩阵大、非对称、开发难 |

</div>
<div>

![w:500](../figures/chap8/fig8-02-partitioned-time-step.svg)

</div>
</div>

---

## B28. 附加质量与 Aitken 动态松弛（教材7.10.2）

<div class="c55">
<div>

定点残差与松弛更新
$$
\mathbf r^{(k)}=\mathcal H(\mathcal F(\mathbf d^{(k)}_\Gamma))-\mathbf d^{(k)}_\Gamma\tag{6.55}
$$
$$
\mathbf d^{(k+1)}_\Gamma=\mathbf d^{(k)}_\Gamma+\omega_k\mathbf r^{(k)}\tag{6.56}
$$
$$
\omega_k=-\omega_{k-1}\frac{(\mathbf r^{(k-1)})^{\mathrm T}(\mathbf r^{(k)}-\mathbf r^{(k-1)})}{\lVert\mathbf r^{(k)}-\mathbf r^{(k-1)}\rVert_2^2}\tag{6.57}
$$

<div class="warm small">

轻结构配稠密流体时，结构的小加速度带动大量流体，显式分区即使各子域稳定也会失稳。减小时间步不能替代算法改进。

</div>
</div>
<div>

![w:460](../figures/chap8/fig8-03-added-mass-relaxation.svg)

<div class="small">

给 $\omega_k$ 设上下限、处理小分母。更强的问题用接口 quasi-Newton、Anderson 加速或整体 Newton。松弛因子并非越小越好。

</div>
</div>
</div>

---

## B29. 多速率时间推进（教材7.10.3）

$$
\Delta t_a=m\,\Delta t_s,\quad m\in\mathbb N\tag{6.58}
$$

$$
p'(t)\approx\sum_\ell p'_\ell L_\ell(t)\tag{6.59}
$$

结构执行 $m$ 个子步，声场在同步时刻推进一次；子步所需声压由已知声学时间层插值。

**五条规则**

1. 每个子域的步长都满足自身稳定性与精度要求
2. 同步时刻对齐，不使用另一求解器尚未算出的未来值
3. 时间插值阶数与子域格式相容，慎用高阶外推
4. 压力与加速度的时间映射尽量保持界面功一致
5. 与统一小时间步结果做时间收敛比较

<div class="box small">

声学步长反而更小时可交换子步角色或取共同同步周期。取全局最小步长最稳但最贵。

</div>

---

## B30. 耦合收敛判据（教材7.10.4）

$$
\eta_\Gamma=\max\left\{\frac{\lVert\mathbf r_d\rVert}{d_{\mathrm{ref}}},\ \frac{\lVert\mathbf r_t\rVert}{F_{\mathrm{ref}}},\ \frac{\lVert\mathbf r_T\rVert}{T_{\mathrm{ref}}},\ \frac{\lVert\mathbf r_q\rVert}{q_{\mathrm{ref}}}\right\}\tag{6.60}
$$

同时检查位移、声压、速度、温度在相邻耦合迭代间的变化。参考尺度要与问题一致，避免零载荷下用相对误差。

| 每个时间步结束还要查 | 对应的错误类型 |
|---|---|
| 流体质量、动量、能量残差 | 子域没解好 |
| 结构动力平衡与约束反力 | 载荷装配、边界条件 |
| 界面总力、总力矩、热流、功率 | 映射不守恒 |
| GCL、网格质量、体积 / 面积不变量 | 网格运动产生源 |
| 多速率同步误差 | 时间层不一致 |

---

## B31. 软件架构（教材7.10.5）

<div class="c55">
<div>

```text
CoupledSolver (physics = coupled)
 ├─ 耦合类型与多区域配置
 ├─ 外迭代 / 瞬态子迭代、Aitken、守恒监控
 ├─ 区域求解器
 │    SimpleSolver · SolidHeatSolver
 │    ElasticSolver · AcousticSolver · NeutronSolver
 ├─ InterfaceMapper
 │    CHT 温度消元 · 面力投影
 │    节点运动插值 · 体积映射
 └─ ALE 网格光顺
      滑移壁面 · 扫过体积 GCL · 双域协同变形
输出：coupling_history.csv
```

</div>
<div>

| `coupling_type` | 内容 |
|---|---|
| `flow_heat` | CHT |
| `flow_structure` | 稳态/瞬态 ALE-FSI |
| `flow_heat_structure` | FTSI |
| `ale_gcl` | 自由流保持 |
| `flow_acoustic` | 气动声学 |
| `structure_acoustic` | 振动声学 |
| `neutron_flow_heat_msr` | 熔盐堆 |
| `neutron_flow_heat_pwr` | 压水堆 |

</div>
</div>

<div class="small">

每个求解器保持独立运行能力，只暴露标准耦合读写接口（载荷注入、状态保存/回滚、界面量读取）。

</div>

---

## B32. 分层验证与后处理量（教材7.11.1—7.11.2）

<div class="columns">
<div>

**八层顺序**
1. 背景流场与动网格 GCL
2. 声场（波速、色散、反射）
3. 流声耦合
4. 流固耦合（位移、总力、附加质量、能量）
5. 共轭传热（双层导热、接触热阻）
6. 热应力（自由膨胀、完全约束）
7. 结构声耦合
8. 多速率与完整系统

</div>
<div>

$$
SPL=20\log_{10}(p_{\mathrm{rms}}/p_{\mathrm{ref}})\tag{6.61}
$$
$$
E_a=\tfrac12\int_{\Omega_a}\Big(\frac{p'^2}{\rho_0c^2}+\rho_0\lvert\mathbf u'\rvert^2\Big)\mathrm d\Omega\tag{6.62}
$$

<div class="box small">

空气 $p_{\mathrm{ref}}=20\ \mu$Pa，水 $1\ \mu$Pa。**热能与机械功分开检查**。PML 吸收是预期出流，不是数值不守恒。显式松耦合下能量漂移往往比位移误差更早暴露时间层问题。

</div>
</div>
</div>

---

## B33. 十六个常见错误（教材7.11.3）

<div class="columns tiny">
<div>

1. 水动力压力 $P$ 与声压 $p'$ 混用，或重复加总压力
2. 忽略 $\partial P/\partial t$ 却直接用 $p'=c^2\rho'$
3. 一阶迎风长时间传声，幅值相位严重衰减
4. 把零梯度/固定压力当普适无反射边界
5. PML 系数在内界面不为零，或辅助变量时间层不同步
6. 流固界面只匹配压力，不查黏性力、力矩、虚功
7. 网格速度不满足 GCL，自由流压力振荡
8. 位移与力映射互不共轭，产生虚假界面能

</div>
<div>

9. CHT 两侧法向不同却直接比带符号热流
10. 自由均匀热膨胀出现应力（查 $T_{\mathrm{ref}}$ 与边界）
11. 结构声耦合只给声压载荷，漏掉法向加速度
12. 紧耦合只查子域残差，不查界面残差
13. 强流固发散时只减小时间步，不分析附加质量
14. 多速率插值用未来值或不一致外推
15. 只展示云图，没有网格、时间步、守恒验证
16. 封闭不可压域不约束流体面积（见 B11—B14）

</div>
</div>

---

## B34. 症状 → 先查什么（讲义归纳）

| 症状 | 最可能的原因 | 检查办法 |
|---|---|---|
| 自由膨胀出现应力 | 参考温度、热载荷几何不一致 | 均匀升温，应力应为 $\sim10^{-12}$ |
| 动网格上均匀流被扰动 | 违反 GCL | 自由流保持试验 |
| 界面能量持续增长 | 映射不共轭、松耦合时间滞后 | 检查 $(\mathbf H^{\mathrm T}\mathbf g)\cdot\mathbf d=\mathbf g\cdot\mathbf H\mathbf d$ |
| 封闭域壁面整体鼓出/凹陷 | 缺面积约束 | 面积与各单元质量不平衡 |
| 耦合发散 | 附加质量 | Aitken、限幅，必要时 quasi-Newton |
| CHT 热量不平衡 | 非匹配面平均方式错误 | 两侧积分热流之差 |
| 位移随网格缓慢爬升 | 锁定（$\nu\to0.5$ 或弯曲） | 换单元类型、$\nu$ 扫描 |
| 峰值应力不收敛 | 几何奇异 | 幂律拟合，改看远场量 |

---

## B35. 上报结果前的验收清单（教材7.5）

<div class="columns">
<div class="card">

### 收敛
- **单场先收敛**：耦合前各子域已过解析解、守恒与网格/时间步测试
- **界面再收敛**：位移、速度、温度、力、热流在**同一时间层**一致
- **结果有收敛证据**：至少两组网格或时间步

</div>
<div class="card">

### 守恒与定义
- **积分量守恒**：总力、总力矩、界面功、总功率、总换热量
- **运动网格不产生源**：自由流保持、GCL、正体积、网格质量
- **后处理量有物理定义**：声能用 $p'$ 与质点速度；热能与机械功分开

</div>
</div>

<div class="warm">

复杂算例还应与解析解、理论参考或文献基准比较；没有参考解时要**明确写出来**。

</div>

---


<!-- _class: divider -->
<!-- _paginate: false -->
<!-- _footer: "" -->

# 算例篇 · 逐组说明

## 每组回答：怎样算？与什么比？得到什么？

---

## C0. 算例总览

<div class="columns">
<div>

### 结构（第4章）：46组
`make validate-elastic`

| 族 | 检验什么 |
|---|---|
| 分片、自由膨胀 | 一致性 |
| Cook、Timoshenko | 弯剪、锁定 |
| Lamé、Kirsch、热圆筒 | 曲面网格收敛阶 |
| L 支架 | 奇异性、冲击 |
| 刚体、纵波、势波 | 质量与时间积分 |
| 阻尼简谐 | 阻尼与相位 |

</div>
<div>

### 流—固—热（第7章）：12组

| 族 | 算例 |
|---|---|
| ALE / FSI（4） | GCL 自由流、弹性通道、瞬态底腔、三面折板 |
| CHT / FTSI（5） | 匹配、非匹配、加热圆柱、热弹性通道、加热翅片 |
| 固体导热（3） | 导热跃变、BDF2 衰减、Robin+热源 |

<div class="box small">

结构算例统一满足：控制体面积闭合 $\le4.44\times10^{-16}$，形函数梯度和 $\le1.02\times10^{-12}$，整体力平衡 $\le1.60\times10^{-11}$。

</div>
</div>
</div>

---

## C1. 分片试验与自由热膨胀（`patch`、`shear_patch`、`free_expansion`）

**怎样算**：畸变混合网格（72 个 CST + 36 个 Q4，91 节点）。① 单向拉伸 $t_x=1000$ Pa；② 纯剪 $\pm500$ Pa；③ 均匀升温 $300\to400$ K、只约束刚体模态。
**与什么比**：线性位移精确解；自由膨胀应力应**恒为零**。

![w:560](../../validation/figures/elastic_patch_contour.svg)

| 试验 | 位移相对 $L_2$ | 应力指标 |
|---|---|---|
| 拉伸 / 纯剪 | $10^{-13}$ 量级 | 相对误差 $\le10^{-11}$ |
| 自由膨胀 | $1.77\times10^{-13}$ | 虚假应力 $2.05\times10^{-12}$ Pa |

---

## C2. 热厚壁圆筒（`thermo_coarse/medium/fine`）

<div class="c45">
<div>

**怎样算**
- $a=1,\ b=2$，平面应变，四分之一模型
- $E=2\times10^5,\ \nu=0.25,\ \alpha_T=1.2\times10^{-5}$
- $T=400-100\ln(r/a)/\ln(b/a)$，$T_{\mathrm{ref}}=300$
- 内外壁自由，两条对称边滚支
- 网格 $8\times16,\ 16\times32,\ 32\times64$

**与什么比**：轴对称热弹性解析解。

</div>
<div>

![w:640](../../validation/figures/elastic_thermo_cylinder_profiles.svg)

| 网格 | 应力相对 $L_2$ | 收敛阶 |
|---|---:|---:|
| $8\times16$ | $5.675\times10^{-3}$ | — |
| $16\times32$ | $1.416\times10^{-3}$ | 2.003 |
| $32\times64$ | $3.537\times10^{-4}$ | 2.001 |

<div class="box small">

曲面网格上对偶面热载荷 (5.196b) 保持二阶。

</div>
</div>
</div>

---

## C3. Cook 变截面悬臂膜（`cook_*`、`fem_*`、`dual_*`）

**怎样算**：平面应变，$E=7\times10^7$ Pa，$\nu=1/3$；左端固支，右端均布剪力 $6.25\times10^6$ Pa；直接 LU。同一网格分别跑 `median_dual` 与 `finite_element`。
**与什么比**：solids4foam 文献细网值中位数 32.24 mm（Code_Aster 32.20、CalculiX 32.27、Elmer 32.28）。

| 网格 | 单元数 | FVM $u_y$ (mm) | FEM $u_y$ (mm) | 最大节点差 | FVM 非对称度 |
|---|---:|---:|---:|---:|---:|
| $8\times8$ Q4 | 64 | 27.479 | 28.698 | 1.653 mm | $1.85\times10^{-2}$ |
| $16\times16$ Q4 | 256 | 30.512 | 30.971 | 0.633 mm | $9.42\times10^{-3}$ |
| $32\times32$ Q4 | 1024 | 31.624 | 31.788 | 0.232 mm | $4.77\times10^{-3}$ |
| $64\times64$ Q4 | 4096 | **32.027** | 32.089 | 0.089 mm | $2.40\times10^{-3}$ |
| $32\times32$ CST | 2048 | 31.593 | 31.593 | $3.61\times10^{-14}$ m | $3.02\times10^{-15}$ |

<div class="box small">

**得到什么**：CST 上 FVM = FEM 到机器精度（A16 的推导）；Q4 上两者随加密单调靠近，细网距参考值 $-0.660\%$。

</div>

---

## C4. Cook 膜：收敛曲线与应力场

![w:820](../../validation/figures/elastic_fvm_fem_cook_comparison.svg)

<div class="small">

两种离散的位移差按约 $O(h^{1.4})$ 衰减；差别来自 Q4 对偶面积分与单元内虚功积分，并非某一方"有错"。粗网格两者都偏硬（低阶单元弯剪耦合）。

</div>

---

## C5. Timoshenko 悬臂梁（`beam_coarse/medium/fine/mixed`）

<div class="c45">
<div>

**怎样算**
- $[0,4]\times[-0.5,0.5]$，$L/H=4$
- 平面应力 $E=3\times10^7,\ \nu=0.3$
- 左端完全固支
- 右端抛物线剪力，总力 $-1000$ N（2 点 Gauss）
- 网格 $24\times6,\ 48\times12,\ 96\times24$ 与混合单元

**与什么比**：二维解析解 $u_y(L,0)=-8.9000$ mm（该解在固支端允许翘曲，与完全固支略有差别）。

</div>
<div>

![w:620](../../validation/figures/elastic_timoshenko_line.svg)

| 网格 | $u_y$ (mm) | 误差 |
|---|---:|---:|
| $24\times6$ | $-8.593$ | 3.45% |
| $48\times12$ | $-8.822$ | 0.875%（阶 1.94） |
| $96\times24$ | $-8.884$ | 0.181% |
| 混合 $48\times12$ | $-8.809$ | 1.02% |

<div class="small">

细网应力相对 $L_2$ 误差 0.267%。

</div>
</div>
</div>

---

## C6. Lamé 厚壁圆筒（`lame_coarse/medium/fine`）

<div class="c45">
<div>

**怎样算**
- 四分之一圆筒，平面应变
- $E=2\times10^5,\ \nu=0.25$
- 内压 1000 Pa，外压 100 Pa
- 对称边滚支
- 曲面 Q4：$8\times16,\ 16\times32,\ 32\times64$

**与什么比**：极坐标解析解（$\sigma_{rr},\sigma_{\theta\theta}$ 与 $u_r$）。

**得到什么**
- 位移 $L_2=1.381\times10^{-4}$（阶 1.998）
- 应力 $L_2=1.742\times10^{-4}$（阶 1.999）
- 同网格 $Q_1$ FEM：$1.657\times10^{-4}$

</div>
<div>

![w:640](../../validation/figures/elastic_lame_profiles.svg)

</div>
</div>

---

## C7. Kirsch 带圆孔平板（`kirsch_coarse/medium/fine`）

<div class="c45">
<div>

**怎样算**
- 四分之一模型，平面应力
- $E=2\times10^5,\ \nu=0.25$
- 外边界施加 Kirsch 解析面力
- 贴体网格 $12\times48,\ 24\times96,\ 48\times192$

**与什么比**：无限大板解析解，孔边 SCF = 3。

| 网格 | 应力 $L_2$ | SCF |
|---|---:|---:|
| 粗 | $5.31\times10^{-3}$ | 2.177 |
| 中 | $1.45\times10^{-3}$ | 2.522 |
| 细 | $3.70\times10^{-4}$ | 2.741 |

</div>
<div>

![w:620](../../validation/figures/elastic_kirsch_contour.svg)

<div class="warm small">

全场应力二阶（1.967），孔边峰值只有一阶：单元中心离孔缘还有半个网格，节点平滑又削掉峰值。**不要用峰值代替全场收敛。**

</div>
</div>
</div>

---

## C8. L 形支架静力：奇异性（`bracket_coarse/medium/fine`）

<div class="c45">
<div>

**怎样算**：$[0,2]\times[0,1]\cup[0,1]\times[1,2]$，顶部固支，右端面均布剪力 $-10$ kPa，三套网格。

| 单元数 | 端挠度 (mm) | 峰值 $\sigma_{vM}$ (kPa) |
|---:|---:|---:|
| 108 | $-22.656$ | 95.81 |
| 432 | $-23.694$ | 135.46 |
| 1728 | $-24.100$ | 185.50 |

**与什么比**：Williams 尖角理论 $\sigma\propto r^{-0.4555}$（$270^\circ$ 缺口）。

**得到什么**：$185.50/135.46=1.369\approx2^{0.453}$，与理论指数吻合。

</div>
<div>

![w:620](../../validation/figures/elastic_l_bracket_contour.svg)

<div class="warm small">

峰值应力**本就不会收敛**。挠度和反力（平衡 $2.09\times10^{-12}$）才是可验收的量；要峰值应力须改几何（倒角）或用断裂力学。

</div>
</div>
</div>

---

## C9. 刚体运动与纵向自由振动（`rigid_body`、`longitudinal_*`）

<div class="columns">
<div>

### 刚体运动
27 个混合单元，全自由，均匀体力，Newmark。
**与什么比**：匀加速精确解，应变应为零。
**得到什么**：位移 $L_2\sim5\times10^{-14}$，应变 $<10^{-15}$，总质量 8 kg、动能 0.05 J 精确。

### 纵向模态
$E=100,\ \nu=0.25,\ \rho=1$，一阶纵向模态初值，积分约一个周期。
网格与步长同时加密：$16\times4/40$、$32\times8/80$、$64\times16/160$。

</div>
<div>

![w:560](../../validation/figures/elastic_longitudinal_history.svg)

| 级别 | 时程 $L_2$ |
|---|---:|
| 粗 | $6.094\times10^{-3}$ |
| 中 | $1.535\times10^{-3}$ |
| 细 | $3.852\times10^{-4}$ |

<div class="small">

阶 1.995，频率误差 $-0.015\%$；只加密时间步（$T/20\to T/160$）阶为 1.96 / 1.94 / 1.81（细步下空间误差开始显现）。

</div>
</div>
</div>

---

## C10. 二维势波模态（`potential_coarse/medium/fine`）

<div class="c45">
<div>

**怎样算**
- 初值取势函数模态 $(m,n)=(2,1)$
- 网格/步数：$16\times8/40$、$32\times16/80$、$64\times32/160$
- Newmark 平均加速度法，无阻尼

**与什么比**：解析模态解的时程。

**得到什么**
- $L_2$（$\times10^{-3}$，粗→细）：74.17 → 18.75 → 4.715
- 阶 1.992
- 能量漂移在 12 位有效数字内为零

</div>
<div>

![w:640](../../validation/figures/elastic_potential_contour.svg)

<div class="box small">

平均加速度法在线性无阻尼系统中保持离散能量：能量零漂移是 Newmark 实现正确的强判据；相位误差仍需靠步长收敛控制。

</div>
</div>
</div>

---

## C11. L 形支架阶跃冲击（`bracket_impact`）

<div class="c45">
<div>

**怎样算**
- 网格 $n=12$（432 单元），平面应力 $E=2\times10^7,\ \nu=0.3,\ \rho=7800$
- 0.01 s 内斜坡加载到 $-10$ kPa
- $\alpha_M=2.0,\ \beta_K=10^{-5}$
- $\Delta t=0.005$ s，积分到 1.5 s

**与什么比**：同网格静力解 $-23.694$ mm。

**得到什么**
- 峰值挠度 $-37.756$ mm
- 动力放大系数 **DAF = 1.593**（无阻尼理想阶跃为 2）

</div>
<div>

![w:640](../../validation/figures/elastic_l_bracket_impact.svg)

</div>
</div>

---

## C12. 阻尼简谐强迫振动（`damped_sub/res/super`）

<div class="c45">
<div>

**怎样算**
- 杆 $L=2,H=0.5$，平面应变
- $\alpha_M=0.6,\ \beta_K=0.008$
- 端部 $t_x=0.1\sin\omega_ft$
- 时域积分到稳态，拟合最后两个周期

**与什么比**
$$
\hat u_x(L)=\frac{F_0\tan(\tilde kL)}{M(1+i\omega_f\beta_K)\tilde k}
$$

</div>
<div>

![w:620](../../validation/figures/elastic_damped_frf.svg)

| $\omega_f/\omega_1$ | 数值幅值 | 解析幅值 | 误差 | 相位 |
|---|---:|---:|---:|---:|
| 0.6 | $2.4176\times10^{-3}$ | $2.4151\times10^{-3}$ | 0.105% | $-0.12$ |
| 1.0 | $9.7539\times10^{-3}$ | $9.7817\times10^{-3}$ | 0.283% | $-1.54$ |
| 1.4 | $1.0379\times10^{-3}$ | $1.0424\times10^{-3}$ | 0.440% | $-2.83$ |

<div class="small">

相位单位 rad：同相 → $-\pi/2$（共振）→ 反相。

</div>
</div>
</div>

---

## C13. 动网格自由流保持（`complex_ale_gcl_freestream`）

<div class="columns">
<div>

**怎样算**
- $[0,1]^2$，$16\times16$，$\rho=1,\ \mu=0.02$
- 均匀来流 $\mathbf U_\infty=(1.5,0.5)$
- 内部节点 1 Hz 正弦扰动，幅值 0.08（最大位移 0.113 m，单元体积变化 >30%）
- $\Delta t=0.04$ 至 $t=1$，BE 与 BDF2

**与什么比**：精确解就是来流本身（误差应为 0）。

</div>
<div>

| 格式 | 速度最大误差 |
|---|---:|
| 后向 Euler | $2.26\times10^{-14}$ |
| BDF2 | $3.62\times10^{-14}$ |

$\max|\Delta p|=1.13\times10^{-13}$，全局质量不平衡 $5.55\times10^{-17}$

<div class="box">

扫过体积通量 (6.31) 从根源上消除了动网格的虚假质量源。

</div>
</div>
</div>

![w:720](../../validation/figures/coupling_complex_ale_gcl.svg)

---

## C14. 非匹配弹性壁面通道 ALE-FSI（`ale_channel_fsi`）

<div class="c45">
<div>

**怎样算**
- 流体 $[0,4]\times[0.2,1]$，$32\times12$，$U=1,\ \mu=0.05$
- 壁板 $[0,4]\times[0,0.2]$，$24\times6$，$E=50,\ \nu=0.3$，底固支、两端滚支
- Aitken 分区迭代

**与什么比**：刚性壁压降 3.593 Pa；一维受限压缩 $u_y=-p(x)h_s/M_s$，$M_s=67.308$。

**得到什么**：最大位移 11.06 mm；压降柔化为 3.587 Pa；总力误差 0；7 步收敛。

</div>
<div>

![w:600](../../validation/figures/coupling_fsi_wall.svg)

<div class="small">

挠度紧贴一维解析线；界面切向载荷造成的小量下游剪切位移是二维模型自然捕捉的效应。

</div>
</div>
</div>

---

## C15. 弹性通道：变形网格

![w:760](../../validation/figures/coupling_fsi_ale_grid.svg)

<div class="small">

流体网格用扩散/拉普拉斯光顺跟随界面，顶壁静止；变形后全部单元保持正体积、正交性良好。流体 $32\times12$ 与结构 $24\times6$ 非匹配，靠重叠段映射传力。

</div>

---

## C16. 瞬态弹性底腔（`complex_fsi_cavity_transient_ale`）

<div class="columns">
<div>

**怎样算**
- 单位方腔 $20\times20$，$\rho=1,\ \mu=0.05$，顶盖 $U=1$
- 底板 $[0,1]\times[-0.15,0]$，两端固支，$16\times3$，$E=250,\ \rho_s=10$
- 流体 BE $\Delta t=0.05$，结构 Newmark（$\alpha_M=0.5,\ \beta_K=0.005$），30 步到 1.5 s
- 每步带状态回滚的 ALE+GCL 子迭代

</div>
<div>

**与什么比**：没有参考解。只检验**不变量**：流体面积应恒为 1。

**得到什么**：峰值位移 0.415 mm（末步 0.210）；$p_0=-0.0199$ Pa；面积误差 $<10^{-14}$；总力误差 $8.5\times10^{-15}$；步均 Aitken 5.8。底板呈 S 形（$x=0.25/0.75$ 处约 $\pm0.20$ mm）。

</div>
</div>

![w:820](../../validation/figures/coupling_complex_fsi_cavity.svg)

<div class="warm small">

精度尚未用时间步与网格收敛确认。

</div>

---

## C17. 流道内三面非匹配悬臂折板（`complex_fsi_baffle_bending`）

<div class="columns">
<div>

**怎样算**
- 通道 $[0,4]\times[0,1]$ 带切口，抛物线入口 $U=0.6$，$Re=30$
- 折板 $[1.45,1.55]\times[0,0.5]$，$3\times15$，$E=2000,\ \nu=0.3$，三个湿面合为一个界面
- 稳态分区迭代；上下壁面网格可切向滑移

</div>
<div>

**与什么比**：Timoshenko 梁量级估算 85.99 mm（假设合力沿高度均布）。

**得到什么**：$F_x=0.964$ N；板端 $u_x=76.41$ mm（差 11.13%）；背风回流 $U_{x,\min}=-0.181$；无网格反转。

</div>
</div>

![w:860](../figures/chap8/res8-fsi-baffle.svg)

<div class="warm small">

挠度已达板高 15%，超出小变形线弹性范围：本算例只检验界面传递与动网格，定量预测需几何非线性结构模型。

</div>

---

## C18. 匹配网格 CHT（`cht_matching_exact`）

<div class="c45">
<div>

**怎样算**
- 流体 $[0,4]\times[0.5,1]$，$k_f=1$，上壁 300 K
- 固体 $[0,4]\times[0,0.5]$，$k_s=4$，下壁 400 K
- 两侧 $24\times10$ 匹配网格

**与什么比**：分段线性解 $T_\Gamma=380$ K，$q''=160$，$Q=640$ W。

**得到什么**：$T_\Gamma=379.99995$ K；$Q=640.002$ W；最大温差 $5.24\times10^{-6}$ K；不平衡 $1.78\times10^{-16}$（139 步）。

</div>
<div>

![w:640](../../validation/figures/coupling_cht_vertical.svg)

<div class="box small">

$y=0.5$ 处斜率按 $4:1$ 折转，正是热流连续 $k_f\partial T_f/\partial y=k_s\partial T_s/\partial y$。

</div>
</div>
</div>

---

## C19. 非匹配网格对流—导热 CHT（`cht_nonmatching_convection`）

<div class="columns">
<div>

**怎样算**：流体 $32\times12$ 对固体 $19\times8$；入口冷流 $T=300$ K、$U=0.5$；固体底 400 K。

**与什么比**：下游应趋近一维精确剖面；两侧积分热流应相等。

**得到什么**
- 界面温度沿程 $359.35\to380.00$ K
- $Q=710.702$ W（比一维 640 W 强化 11.0%）
- 前缘局部热流超过 400 W/m²
- 热流不平衡 $2.24\times10^{-15}$（127 步）

</div>
<div>

![w:560](../../validation/figures/coupling_cht_contour.svg)

<div class="small">

上：匹配工况（等温线水平）；下：非匹配对流工况（前缘热边界层与固体轴向导热）。

</div>
</div>
</div>

---

## C20. 横掠加热厚壁圆柱 CHT（`complex_cht_heated_cylinder`）

<div class="columns">
<div>

**怎样算**
- 流体 O 型网格 $r\in[0.5,4.5]$（64×26），$Re_D=20,\ Pr=1$，$k_f=0.1$
- 固体环 $r\in[0.25,0.5]$（48×8），$k_s=1$，内壁 400 K
- 64 对 48 的**封闭曲线非匹配**界面

</div>
<div>

**与什么比**：低 $Re$ 圆柱经验关联 $\overline{Nu}\approx2.55$（量级对照）。

**得到什么**：$T_{\mathrm{stag}}=386.0<T_{\mathrm{wake}}=395.7$ K；$\overline{Nu}=2.960$；$Nu_{\mathrm{stag}}/Nu_{\mathrm{wake}}=4.35$；热流不平衡 $2.46\times10^{-6}$。

</div>
</div>

![w:860](../../validation/figures/coupling_complex_cht_cylinder.svg)

---

## C21. 加热弹性通道 FTSI（`heated_channel_thermoelastic_ftsi`）

<div class="c45">
<div>

**怎样算**
- 冷流 $32\times10$（$U=0.5$，300 K）掠过热弹性板 $24\times8$
- $k_s=4$，底 400 K，$E=2000,\ \nu=0.25,\ \alpha_T=4\times10^{-4}$
- 底固支、两端 `rollerX`；双域网格协同变形

**与什么比**：一维受限平面应变解
$$
u_y=\frac{1+\nu}{1-\nu}\alpha_T\int_0^{h_s}\Delta T\,\mathrm dy-\frac{h_s}{M_s}p
$$
$M_s=2400$ Pa。

</div>
<div>

![w:600](../../validation/figures/coupling_ftsi_wall.svg)

**得到什么**：抬升 $26.03\to29.62$ mm，出口参考 29.64 mm（0.059%）；平均固体温度 375.95 K；不平衡 $7.81\times10^{-16}$；力误差 0；5 步外迭代，位移残差 $5.41\times10^{-8}$。

</div>
</div>

---

## C22. 这条一维参考解是怎么来的

横向受限（$\varepsilon_{xx}=0$）、平面应变、顶面受压 $\sigma_{yy}=-p$：

$$
\sigma_{yy}=M_s\,\varepsilon_{yy}-\beta_{\mathrm{th}}\Delta T,\qquad M_s=\frac{E(1-\nu)}{(1+\nu)(1-2\nu)},\quad\beta_{\mathrm{th}}=\frac{E\alpha_T}{1-2\nu}
$$

解出应变：

$$
\varepsilon_{yy}=\frac{\beta_{\mathrm{th}}\Delta T-p}{M_s}=\frac{1+\nu}{1-\nu}\,\alpha_T\Delta T-\frac{p}{M_s}
$$

沿厚度积分即得上一页公式。

<div class="columns">
<div class="box">

**为什么放大系数是 $(1+\nu)/(1-\nu)$**：横向不能膨胀，热应变"挤"到了厚度方向。$\nu=0.25$ 时放大 $5/3$ 倍。

</div>
<div class="box">

核对：纯导热剖面固体平均 390 K，$\Delta T_{\mathrm{avg}}=90$ K，$u_y=\tfrac53\times4\times10^{-4}\times90\times0.5=30.00$ mm，即一维极限。

</div>
</div>

---

## C23. 热弹性通道：三场云图

![w:800](../../validation/figures/coupling_ftsi_contour.svg)

<div class="small">

热膨胀占主导：界面整体**向上**抬升（与纯水力 FSI 中壁面被压下相反），流道收缩、下游流速加快；固体应力主要来自横向受限的热压缩。

</div>

---

## C24. 冷横流中的加热柔性翅片（`complex_ftsi_heated_fin`）

<div class="c45">
<div class="small">

**怎样算**
- 流道与翅片几何同 C17
- 流体 $T_{\mathrm{in}}=300$ K，$k_f=0.1,\ c_p=2$
- 固体 $k_s=2$，底 400 K，$E=2000,\ \nu=0.3,\ \alpha_T=2.5\times10^{-4}$
- `deform_solid_heat_mesh = true`：每次外迭代同时变形两套热工网格并重建映射

**与什么比**：冷态折板 76.41 mm（C17）。

**得到什么**
- 端部位移 $(82.68,\ +13.02)$ mm
- 迎风面 377.3 K，背风面 377.7 K
- 界面几何缝隙 $5.0\times10^{-13}$ m
- CHT 不平衡 $4.22\times10^{-7}$

</div>
<div>

![w:660](../../validation/figures/coupling_complex_ftsi_fin.svg)

</div>
</div>

---

## C25. 固体导热基础算子（3组）

| 算例 | 设置 | 参考 | 结果 |
|---|---|---|---|
| `solid_heat_composite_jump` | 一维两段，$k=10:1$，两端 400 / 300 K | $T_{\mathrm{if}}=390.909$ K（调和平均） | 最大温度相对误差 $1.66\times10^{-11}$ |
| `solid_heat_robin_source` | 隐式 Robin $h=10$ + 体热源 $q'''=200$ | $T_{\max}=317.014$ K | 317.042 K，相对误差 $1.8\times10^{-3}$ |
| `solid_heat_transient_bdf2` | 300 K 平板两端突升 400 K，$\alpha=0.05$，BDF2 | 傅里叶级数解（$t=1$ s） | $\Delta t=0.05\to0.025$：$1.335\times10^{-3}\to1.211\times10^{-3}$ |

<div class="columns">
<div class="box">

**为什么要单独测**：CHT 的调和热导与 Robin 隐式处理就建立在这三个算子上。单场先通过，耦合出错才好定位。

</div>
<div class="warm">

BDF2 算例减半步长误差只降约 9%：网格固定为 $20$ 单元，**空间误差已主导**。它验证了数值解正确，但**不能**单独证明时间二阶。

</div>
</div>

---

## C26. 流—固—热算例一览

<div class="small">

| 算例 | 关键结果 | 对照 | 守恒 / 收敛 |
|---|---|---|---|
| GCL 自由流 | 误差 $\sim10^{-14}$ | 精确来流 | 质量 $5.55\times10^{-17}$ |
| 弹性通道 FSI | 11.06 mm；3.593→3.587 Pa | 一维压缩 | 力误差 0，7 步 |
| 瞬态底腔 | 峰值 0.415 mm | 无参考解 | 面积 $<10^{-14}$ |
| 三面折板 | 76.41 mm | 梁估算 85.99 mm | 力误差 0 |
| 匹配 CHT | 379.99995 K | 解析 380 K | $1.78\times10^{-16}$ |
| 非匹配 CHT | $Q=710.702$ W | 下游趋近 1D | $2.24\times10^{-15}$ |
| 加热圆柱 | $\overline{Nu}=2.960$ | 关联式 2.55 | $2.46\times10^{-6}$ |
| 热弹性通道 | 29.62 mm | 1D 29.64 mm | $7.81\times10^{-16}$ |
| 加热翅片 | (82.68, 13.02) mm | 冷态 76.41 mm | 缝隙 $5\times10^{-13}$ m |

</div>

<div class="warm small">

三类"对照"强度不同：**解析解**能给出误差；**理论估算/关联式**只能看量级；**无参考解**的只能检验守恒与稳定。

</div>

---

## 尚未覆盖与下一步

<div class="columns">
<div class="card">

### 验证上
- 瞬态底腔、折板没有参考解，缺系统的网格/时间步收敛
- 建议下一步：Turek–Hron 类 FSI 基准
- 加热圆柱的 $\overline{Nu}$ 只做了量级对照

</div>
<div class="card">

### 模型与格式上
- 无抗锁定单元（混合 $u$–$p$、SRI、B-bar）
- 仅小变形线弹性
- 非重合固体网格的 FTSI 缺边界温度融合
- 面积约束只支持一个封闭域 + 一个湿界面

</div>
</div>

---

## 复现

```bash
make -j
make validate-elastic             # 第4章结构算例
make validate-coupling            # 标准耦合算例
make validate-coupling-complex    # 复杂耦合算例
python textbook/ppt/make_structure_coupling_figures.py        # 讲义补充图（--run 重算锁定数据）

cmake -S . -B build-cmake && cmake --build build-cmake
ctest --test-dir build-cmake -L unit                          # 单元测试
```

<div class="small">

结果归档：`validation/elastic*_metrics.csv`、`validation/coupling*_metrics.csv`；图在 `validation/figures/`。验证报告：`validation/coupling_validation.md`、`validation/coupling_complex_validation.md`。

</div>

---

## 教材章节 ↔ 幻灯片

<div class="columns small">
<div>

| 第4章 | 幻灯片 |
|---|---|
| 4.1 控制方程与离散路线 | A1—A4 |
| 4.2 插值、等参、$\mathbf B\,\mathbf D$ | A5—A11 |
| 4.3 中位对偶离散 | A12—A20, C1—C2 |
| 4.4 三维 | A21—A23 |
| 4.5 边界与反力 | A25—A27 |
| 4.6 静力与动力 | A28—A33, C3—C12 |
| 4.7 流程与验证 | A34—A36 |

</div>
<div>

| 第7章 | 幻灯片 |
|---|---|
| 7.2—7.3 统一观点与流程 | B1—B4 |
| 7.7 耦合系统描述 | B5—B7 |
| 7.8 ALE 与映射 | B8—B18, C13—C17 |
| 7.9 热耦合 | B19—B26, C18—C25 |
| 7.10 分区与多速率 | B27—B31 |
| 7.11 验证与常见错误 | B32—B34 |
| 7.5 验收清单 | B35 |

</div>
</div>

---

<!-- _class: lead -->
<!-- _paginate: false -->

# 记住五句话

## 1. 结构离散 = 节点小块上的力平衡
## 2. 三角形上 FVM 就是 FEM，四边形上不是
## 3. 界面传递要守住总力、总热量和虚功
## 4. 动网格先过自由流，封闭域还要守住面积
## 5. 残差小只说明迭代停了，不说明结果对

<div class="foot">教材：textbook/Chap4-structure-steady-dynamics.md、textbook/Chap7-flow-structure-heat.md</div>
