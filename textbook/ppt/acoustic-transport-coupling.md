---
marp: true
theme: default
size: 16:9
paginate: true
footer: 计算多物理场 · 声学输运与耦合：直观解释、完整推导及40组计算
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
.columns{display:grid;grid-template-columns:1fr 1fr;gap:20px;align-items:start}.cols3{display:grid;grid-template-columns:1fr 1fr 1fr;gap:15px;align-items:start}.c55{display:grid;grid-template-columns:56% 44%;gap:18px;align-items:start}.c45{display:grid;grid-template-columns:44% 56%;gap:18px;align-items:start}
.small{font-size:19px}.tiny{font-size:16px}.box,.warm,.card{border-radius:7px;padding:9px 13px;margin-top:7px}.box{background:#e7f1f5;border-left:5px solid #137c8b}.warm{background:#fff1e8;border-left:5px solid #ef8354}.card{background:#fff;border:1.5px solid #c9dfe5}.center{text-align:center}.foot{font-size:17px;color:#536c7c;margin-top:12px}
img{display:block;margin:5px auto;max-width:100%;max-height:420px;object-fit:contain}
section.lead{background:linear-gradient(135deg,#eaf3f6,#f7fafc 60%,#e4f1f5);display:flex;flex-direction:column;justify-content:center}section.lead h1{font-size:45px;border:0}section.lead h2{font-size:26px;border:0;color:#137c8b}
section.divider{background:linear-gradient(135deg,#0d3f60,#137c8b);color:#fff;display:flex;flex-direction:column;justify-content:center}section.divider h1{color:#fff;border-color:#ef8354}section.divider h2{color:#cceef5;border:0;font-weight:400}
section::after{color:#6c8391;font-size:15px}
</style>

<!-- _class: lead -->
<!-- _paginate: false -->

# 声学输运与流—固—声耦合

## 直观解释 + 逐步推导 + 40组声学及耦合声学计算

先理解“波怎样走、边界怎样反射、两个场怎样交换”，再沿教材逐步推出**控制方程、有限体积矩阵和耦合算法**，最后逐组看懂每个算例的**输入、计算、比较量和结果**。

<div class="foot">对应教材：第5章、第8章；结果取自当前 validation CSV 指标表</div>

---

## 1. 先建立三个直观问题

<div class="cols3">
<div class="card">

### 波怎样传播？
静止介质中，声压扰动以速度 $c_0$ 向外传播。有背景流 $\mathbf U$ 时，声波被“带着走”：下游更快、上游更慢。

**看：** 波形、波长、相速度。

</div>
<div class="card">

### 波怎样与边界作用？
硬壁反射；阻抗边界部分反射；匹配吸收边界让正入射波离开；两种介质界面产生 Fresnel 反射和透射。

**看：** 反射系数、透射系数、能量流出。

</div>
<div class="card">

### 两个场怎样耦合？
流场给声场背景介质和声源；声压推动结构；结构法向加速度又推动声波。

**看：** 同一时间层的力、运动与能量是否一致。

</div>
</div>

<div class="box">

本讲义覆盖 **33 组独立声学计算/对比 + 1 个圆柱风鸣音工作流 + 6 组流声/固声耦合计算 = 40 组**。每一组都在后文点名。

</div>

---

## 2. 符号先分清：水动力压力不是声压

| 符号 | 直观含义 | 在计算中的作用 |
|---|---|---|
| $P$ | 不可压背景流的水动力压力，可含涡脱落脉动 | 流场求解、结构平均载荷、部分流致声源 |
| $p'$ | 可压缩介质中的小声学扰动 | 声学求解器的主未知量 |
| $\mathbf U$ | 背景流速度 | 对流声波、改变有效传播速度 |
| $\mathbf u'$ | 声学质点振速 | 与 $p'$ 一起决定真实声能 |
| $\rho_0,c_0$ | 背景密度和声速 | 介质惯性与可压缩性；$Z_0=\rho_0c_0$ 为声阻抗 |
| $\mathbf d$ | 结构位移 | 流固界面几何、固声界面运动 |

<div class="warm">

静止、均匀介质且 $P$ 定常时，才有最简单的 $p'=c_0^2\rho'$。若 $P(t)$ 也快速变化，流声分解中还要保留相应源项，不能随意把两种压力合并。

</div>

---

## 3. 控制方程：两句话就能记住

小振幅、无黏声学先写成一阶守恒系统：

$$
\frac{1}{\rho_0c_0^2}\frac{\partial p'}{\partial t}+\nabla\cdot\mathbf u'=0,
\qquad
\rho_0\frac{\partial\mathbf u'}{\partial t}+\nabla p'=0.
$$

- 第一式：**体积被压缩，压力就变化**。
- 第二式：**压力不均匀，流体微团就加速**。

消去 $\mathbf u'$，得到静止介质波动方程：

$$
\boxed{\frac{1}{c_0^2}\frac{\partial^2p'}{\partial t^2}-\nabla^2p'=0}.
$$

均匀背景流下，时间导数换成随流导数 $\mathcal D_0=\partial_t+\mathbf U\cdot\nabla$：

$$
\frac{1}{c_0^2}\mathcal D_0^2p'-\nabla^2p'=0
\quad\Longrightarrow\quad
(\omega-\mathbf U\cdot\mathbf k)^2=c_0^2|\mathbf k|^2.
$$

所以沿波方向的相速度是 $c_{\mathrm{ph}}=c_0+\mathbf U\cdot\hat{\mathbf k}$（取正行波）。

---

<!-- _class: divider -->
<!-- _paginate: false -->

# Track A · 控制方程与有限体积推导

## 教材第5章：控制方程 → 空间离散 → 时间积分 → 边界 → 声源 → 稳定性与验证

---

## A1. 从 Euler 方程到线性声学（教材5.1.1，第一至三步）

**目标：** 不先背波动方程，而是从质量与动量守恒逐行得到它。

瞬时量拆成局部均匀平均量与小扰动：$p=p_0+p'$、$\rho=\rho_0+\rho'$、$\mathbf u=\mathbf u_0+\mathbf u'$。忽略黏热耗散、外力和二阶扰动，快速过程取等熵关系 $p'=c_0^2\rho'$。

<div class="columns small">
<div class="card">

**① 连续方程展开**
$$
\frac{\partial\rho}{\partial t}+\nabla\cdot(\rho\mathbf u)=0
$$
扣除平均场并忽略 $\nabla\cdot(\rho'\mathbf u')$：
$$
\frac{\partial\rho'}{\partial t}+\mathbf u_0\cdot\nabla\rho'
+\rho_0\nabla\cdot\mathbf u'=0.
$$

</div>
<div class="card">

**② 动量方程展开**
$$
\rho(\partial_t\mathbf u+(\mathbf u\cdot\nabla)\mathbf u)=-\nabla p
$$
均匀平均流下 $\nabla\mathbf u_0=0$，线性化得：
$$
\rho_0(\partial_t\mathbf u'+(\mathbf u_0\cdot\nabla)\mathbf u')=-\nabla p'.
$$

</div>
</div>

定义随流导数 $\mathcal D_0=\partial_t+\mathbf u_0\cdot\nabla$，两式就变成
$$
\boxed{\frac{1}{\rho_0c_0^2}\mathcal D_0p'+\nabla\cdot\mathbf u'=0},
\qquad
\boxed{\mathcal D_0\mathbf u'=-\frac1{\rho_0}\nabla p'}.
$$

---

## A2. 消去速度，得到对流波动方程（教材5.1.1，第四至六步）

对连续方程再作用一次 $\mathcal D_0$。局部常系数时可交换 $\mathcal D_0$ 与 $\nabla\cdot$：
$$
\frac1{\rho_0c_0^2}\mathcal D_0^2p'
=\nabla\cdot\left(\frac1{\rho_0}\nabla p'\right).
$$

<div class="c55 small">
<div>

**展开二阶随流导数**
$$
\begin{aligned}
\mathcal D_0^2p'
&=(\partial_t+\mathbf u_0\cdot\nabla)^2p'\\
&=p'_{tt}+2\mathbf u_0\cdot\nabla p'_t
+\mathbf u_0\cdot\nabla(\mathbf u_0\cdot\nabla p').
\end{aligned}
$$

</div>
<div>

**用 $\mathbf u_0=c_0\mathbf M$ 整理**
$$
\boxed{
\frac{p'_{tt}}{\rho_0c_0^2}
=\nabla\cdot\!\left(\frac{\nabla p'}{\rho_0}\right)
-\frac{2}{\rho_0c_0}\partial_t(\mathbf M\cdot\nabla p')
-\frac1{\rho_0}\mathbf M\cdot\nabla(\mathbf M\cdot\nabla p')}.
$$

</div>
</div>

**每一项的意义：** 左端是局部压力惯性；右端依次是静止介质扩散、平均流的时空混合项、二阶对流修正。$\mathbf M=0$ 时立即恢复经典波动方程。

<div class="warm tiny">

交换求导和展开 $\mathbf u_0=c_0\mathbf M$ 都使用局部均匀、定常平均流。强非均匀背景会多出系数梯度项，大振幅、熵波、涡波或激波问题需要更完整方程。

</div>

---

## A3. 张量形式与平面波检验（教材5.1.2）

单元内 $\nabla\cdot\mathbf M=0$ 时，用乘积法则把二阶对流项合并：
$$
\mathbf M\cdot\nabla(\mathbf M\cdot\nabla p')
=\nabla\cdot[(\mathbf M\otimes\mathbf M)\nabla p'].
$$

因此
$$
\boxed{
\frac{p'_{tt}}{\rho_0c_0^2}
=\nabla\cdot\!\left(\frac1{\rho_0}\mathsf A\nabla p'\right)
-\frac{2}{\rho_0c_0}\partial_t(\mathbf M\cdot\nabla p')},
\qquad \mathsf A=\mathsf I-\mathbf M\otimes\mathbf M.
$$

<div class="columns small">
<div class="card">

**为什么 $\mathsf A$ 重要？**
- 沿流向特征值：$1-|\mathbf M|^2$；
- 垂直流向特征值：1；
- 亚声速 $|\mathbf M|<1$ 时正定；接近声速时流向刚度趋零。

</div>
<div class="card">

**符号自检：代入平面波**
$$
p'=\widehat p e^{\mathrm i(\mathbf k\cdot\mathbf x-\omega t)}
\Longrightarrow
\boxed{(\omega-\mathbf u_0\cdot\mathbf k)^2=c_0^2|\mathbf k|^2}.
$$

若漏掉混合项或 $M_xM_y$ 交叉项，就不能得到这个完全平方。

</div>
</div>

---

## A4. 中位对偶几何：先明确“在哪里积分”（教材5.1.3、5.2.1）

<div class="c55">
<div>

- **原始单元 $\Omega_e$**：存储 $(\rho_{0e},c_{0e},\mathbf M_e)$，并用 $N_a$ 插值声压：
$$
p'_e=\sum_aN_ap'_a,\qquad \nabla p'_e=\sum_ap'_a\nabla N_a.
$$
- **节点控制体 $\Omega_a$**：连接相邻单元的边中点与单元中心；在其上执行 FVM 体积分和边界通量平衡。
- **内部对偶面 $\Gamma_{a,e}$**：连接“边中点—单元中心—边中点”的两段折线。

等参梯度由 $\nabla_{\mathbf x}N_a=\mathbf J^{-1}\nabla_{\boldsymbol\xi}N_a$ 计算，$\sum_aN_a=1$ 保证常场零梯度。

</div>
<div>

<img src="../figures/chap5/fvm-01-dual-control-volume.svg" alt="节点中心中位对偶控制体的构造">

<div class="tiny box">

**装配前的三个几何自检：** $\sum_a|\Omega_{a,e}|=|\Omega_e|$；闭合控制体 $\sum_s\mathbf A_s=0$；$\sum_a\nabla N_a=0$。畸变 Q4 的子控制体面积必须按实际多边形计算，不能一律取 $A_e/4$。

</div>
</div>
</div>

---

## A5. 控制体积分：时间项怎样成为质量矩阵（教材5.2.1）

对节点控制体 $\Omega_a$ 积分，而不是用 $N_a$ 加权：
$$
\int_{\Omega_a}\frac{\ddot p'}{\rho_0c_0^2}\,d\Omega
+\int_{\Omega_a}\frac{2\partial_t(\mathbf M\cdot\nabla p')}{\rho_0c_0}\,d\Omega
-\int_{\partial\Omega_a}\frac{(\mathsf A\nabla p')\cdot\mathbf n}{\rho_0}\,d\Gamma
=\int_{\Omega_a}\mathcal S\,d\Omega.
$$

<div class="columns small">
<div class="card">

**时间项局部化**
用节点值 $\ddot p'_a$ 代表该控制体的平均二阶导数：
$$
\int_{\Omega_{a,e}}\frac{\ddot p'}{\rho_0c_0^2}\,d\Omega
\approx \frac{|\Omega_{a,e}|}{\rho_{0e}c_{0e}^2}\ddot p'_a.
$$

</div>
<div class="card">

**得到对角集中质量**
$$
\boxed{g_a=\sum_{e\in\mathcal E_a}g_a^e,\qquad
g_a^e=\frac{|\Omega_{a,e}|}{\rho_{0e}c_{0e}^2}}.
$$

这就是 $\mathsf M=\operatorname{diag}(g_a)$ 的来源：可压缩系数乘以节点所控制的真实面积/体积。

</div>
</div>

---

## A6. 散度定理：空间项怎样成为对偶面通量（教材5.2.2）

将内部对偶面与真实物理边界分开：
$$
-\int_{\partial\Omega_a}\frac{(\mathsf A\nabla p')\cdot\mathbf n}{\rho_0}\,d\Gamma
=-\sum_e\int_{\Gamma_{a,e}}\frac{(\mathsf A_e\nabla p'_e)\cdot\mathbf n}{\rho_{0e}}\,d\Gamma
-\int_{\Gamma_{a,b}}q_n\,d\Gamma.
$$

代入 $\nabla p'_e=\sum_bp'_b\nabla N_b$，直接得到单元刚度块：
$$
\boxed{K_{ab}^e\approx-\sum_{s\subset\Gamma_{a,e}}
\frac{(\mathsf A_e\nabla N_b(\mathbf x_s))\cdot\mathbf A_s}{\rho_{0e}}}.
$$

<div class="box small">

**局部守恒不是额外假设：** 两个相邻节点控制体共享同一面段，梯度在同一 $\mathbf x_s$ 求值，而 $\mathbf A_{s,a'}=-\mathbf A_{s,a}$，所以一个控制体的流出恰好等于另一个的流入。

</div>

二维逆时针外法向有向面积取 $\mathbf A_s=(\Delta y_s,-\Delta x_s)$。该公式同时保留静止扩散和 $M_xM_y$ 等交叉导数。

---

## A7. 混合矩阵与完整半离散系统（教材5.2.3—5.2.4）

混合时空项在子控制体体积上积分：
$$
\boxed{C_{ab}^{e,\mathrm{conv}}
\approx\frac{2|\Omega_{a,e}|}{\rho_{0e}c_{0e}}
\mathbf M_e\cdot\nabla N_b(\mathbf x_{a,e}^*)}.
$$

它作用于 $\dot{\mathbf p}$，一般非对称，主要描述对流输运，**不等于物理阻尼**。

每条真实边界边由两个端点各分半边长 $A_f/2$：
$$
\int_{\Gamma_{a,b}}q_n\,d\Gamma
\approx\sum_{f\ni a}\frac{A_f}{2}q_{n,f}.
$$

最后把内部通量、物理边界和体积声源组装成
$$
\boxed{\mathsf M\ddot{\mathbf p}+\mathsf C\dot{\mathbf p}+\mathsf K\mathbf p=\mathbf F(t)}.
$$

| 组成 | 来自哪一步 |
|---|---|
| $\mathsf M$ | 子控制体时间积分 $g_a$ |
| $\mathsf C$ | 平均流混合项 + 阻抗/吸收边界阻尼 |
| $\mathsf K$ | 内部对偶面通量 + 含流边界切向项 |
| $\mathbf F$ | 体积声源 + 振动壁自然边界输入 |

---

## A8. 为什么 CST 上 FVM 与 FEM 等价（教材5.2.5）

FEM 是用 $N_a$ 在原始单元上加权；FVM 是用1在节点对偶控制体上积分。两者概念不同，但 CST 三角形存在几何恒等式：
$$
\int_{\Gamma_{a,e}}\mathbf n\,d\Gamma=-A_e\nabla N_a,
\qquad |\Omega_{a,e}|=A_e/3=\int_{\Omega_e}N_a\,d\Omega.
$$

代入对偶面刚度：
$$
K_{ab}^{e,\mathrm{FVM}}
=-\frac{(\mathsf A_e\nabla N_b)\cdot(-A_e\nabla N_a)}{\rho_{0e}}
=\frac{A_e}{\rho_{0e}}\nabla N_a\cdot(\mathsf A_e\nabla N_b)
=K_{ab}^{e,\mathrm{FEM}}.
$$

<div class="columns tiny">
<div class="box">

**CST 结论**：质量、混合项和刚度逐系数相等，数值对比最大节点差 $10^{-13}$。

</div>
<div class="warm">

**Q4 已经不同**：单位正方形节点行模板为 FVM $(3/4,-1/4,-1/4,-1/4)$，$Q_1$ FEM 为 $(2/3,-1/6,-1/3,-1/6)$。畸变 Q4 的对偶矩阵还可能非对称。

</div>
</div>

---

## A9. 双介质 Fresnel 系数：由连续条件解出（教材5.2.6）

界面两侧写右行入射波、左行反射波和右行透射波：
$$
p'_1=e^{\mathrm i(k_1x-\omega t)}+Re^{\mathrm i(-k_1x-\omega t)},\qquad
p'_2=Te^{\mathrm i(k_2x-\omega t)}.
$$

<div class="columns small">
<div class="card">

**① 界面声压连续**
$$1+R=T.$$

**② 法向质点速度连续**
由 $-\mathrm i\omega\rho_j u'_j=-\partial_xp'_j$：
$$
\frac{1-R}{Z_1}=\frac{T}{Z_2},\qquad Z_j=\rho_jc_j.
$$

</div>
<div class="card">

**③ 联立**
$$Z_2(1-R)=Z_1(1+R)
\Longrightarrow
\boxed{R=\frac{Z_2-Z_1}{Z_2+Z_1},\quad T=1+R=\frac{2Z_2}{Z_1+Z_2}}.$$

共享节点保证声压连续；两侧对偶通量自然叠加保证弱形式速度连续，无需额外内部边界。

</div>
</div>

---

## A10. 显式中心差分：Taylor 展开到更新式（教材5.3.1）

对 $p^{n\pm1}$ 在 $p^n$ 处作 Taylor 展开，相加、相减分别得到
$$
\ddot p^n=\frac{p^{n+1}-2p^n+p^{n-1}}{\Delta t^2}+O(\Delta t^2),
\qquad
\dot p^n=\frac{p^{n+1}-p^{n-1}}{2\Delta t}+O(\Delta t^2).
$$

代入 $\mathsf M\ddot{\mathbf p}+\mathsf C\dot{\mathbf p}+\mathsf K\mathbf p=\mathbf F$ 并收集 $\mathbf p^{n+1}$：
$$
\boxed{
\left(\frac{\mathsf M}{\Delta t^2}+\frac{\mathsf C}{2\Delta t}\right)\mathbf p^{n+1}
=\mathbf F^n-\mathsf K\mathbf p^n+\frac{2\mathsf M}{\Delta t^2}\mathbf p^n
+\left(\frac{\mathsf C}{2\Delta t}-\frac{\mathsf M}{\Delta t^2}\right)\mathbf p^{n-1}}.
$$

<div class="warm small">

**两个实现要点：** ① $\mathsf C=0$ 且 $\mathsf M$ 对角时才真正逐点显式；含对流或边界阻尼时仍可能要求解线性系统。② 初始虚时间层应由 $\mathbf p^{-1}=\mathbf p^0-\Delta t\dot{\mathbf p}^0+\tfrac12\Delta t^2\ddot{\mathbf p}^0$ 构造，不能随意令 $\mathbf p^{-1}=\mathbf p^0$。

</div>

---

## A11. Newmark：把新时刻加速度反解成有效刚度（教材5.3.2）

Newmark 假设 （$\mathbf v_p=\dot{\mathbf p}$、$\mathbf a_p=\ddot{\mathbf p}$）
$$
\mathbf p_{n+1}=\mathbf p_n+\Delta t\mathbf v_n+\Delta t^2[(\tfrac12-\beta)\mathbf a_n+\beta\mathbf a_{n+1}],
$$
$$
\mathbf v_{n+1}=\mathbf v_n+\Delta t[(1-\gamma)\mathbf a_n+\gamma\mathbf a_{n+1}].
$$

以 $\mathbf p_{n+1}$ 为主未知量反解：
$$
\mathbf a_{n+1}=a_0(\mathbf p_{n+1}-\mathbf p_n)-a_2\mathbf v_n-a_3\mathbf a_n,
$$
$$
\mathbf v_{n+1}=a_1(\mathbf p_{n+1}-\mathbf p_n)-a_4\mathbf v_n-a_5\mathbf a_n.
$$

代入新时刻平衡，得到 $\widehat{\mathsf K}\mathbf p_{n+1}=\widehat{\mathbf F}_{n+1}$：
$$
\boxed{\widehat{\mathsf K}=\mathsf K+a_0\mathsf M+a_1\mathsf C},
$$
$$
\widehat{\mathbf F}_{n+1}=\mathbf F_{n+1}
+\mathsf M(a_0\mathbf p_n+a_2\mathbf v_n+a_3\mathbf a_n)
+\mathsf C(a_1\mathbf p_n+a_4\mathbf v_n+a_5\mathbf a_n).
$$

<div class="tiny box">

$a_0=1/(\beta\Delta t^2)$，$a_1=\gamma/(\beta\Delta t)$，$a_2=1/(\beta\Delta t)$，$a_3=1/(2\beta)-1$，$a_4=\gamma/\beta-1$，$a_5=\Delta t(\gamma/\beta-2)/2$。平均加速度法 $\beta=1/4,\gamma=1/2$ 二阶且无数值耗散；初始加速度由 $\mathsf M\mathbf a_0=\mathbf F_0-\mathsf C\mathbf v_0-\mathsf K\mathbf p_0$ 求得。

</div>

---

## A12. 频域 Helmholtz 形式（教材5.3.3）

系数不随时间变化、源和响应都是稳态简谐量时，取时间因子 $e^{\mathrm i\omega t}$，半离散系统 $\mathsf M\ddot{\mathbf p}+\mathsf C\dot{\mathbf p}+\mathsf K\mathbf p=\mathbf F$ 直接变为

$$
\boxed{(-\omega^2\mathsf M+\mathrm i\omega\mathsf C+\mathsf K)\widehat{\mathbf p}=\widehat{\mathbf F}}.
$$

<div class="columns small">
<div class="card">

**适合做什么**
- 扫频；
- 阻抗边界（含频变阻抗）；
- 模态分析。

不需要逐步推进，但每个频率都要解一次复数稀疏系统。

</div>
<div class="warm">

平均流和阻抗可能使矩阵**非对称、非 Hermitian**，不能直接套用只适用于实对称正定矩阵的求解器。

时间积分只依赖 $\mathsf M,\mathsf C,\mathsf K,\mathbf F$，与边界和声源的具体形式无关；后者在 A13—A16 给出。

</div>
</div>

---

## A13. 硬壁、振动壁与阻抗：从 Euler 方程到边界矩阵（教材5.4.1—5.4.2）

由 $\rho_0\dot{\mathbf u}'=-\nabla p'$ 投影到声学外法向：
$$
\frac{\partial p'}{\partial n}=-\rho_0\dot u'_n=-\rho_0a_n.
$$

<div class="columns small">
<div class="card">

**硬壁与振动壁**
- 硬壁 $a_n=0$：自然通量为零；
- 振动壁给定 $a_n$：成为 Neumann 载荷，端点分半边长 $A_f/2$ 装配。

**局部阻抗 $p'=Zu'_n$**
对时间求导并代入 Euler：
$$
\frac{\partial p'}{\partial n}=-\frac{\rho_0}{Z}p'_t.
$$

</div>
<div class="card">

**边界矩阵来自通量**
静止介质 $q_n=\rho_0^{-1}p'_n=-Z^{-1}p'_t$，移入左端：
$$
\boxed{C_{aa}^{b,f}=\frac{A_f}{2Z}}.$$

$Z=\rho_0c_0$ 时得到 $\frac1{c_0}p'_t+p'_n=0$，精确吸收正入射平面波；$Z\to\infty$ 回到硬壁。系数为正，所以是耗散而非能量输入。

</div>
</div>

<div class="box tiny">

**耦合时的符号：** $\mathbf n_a$ 为声学域外法向，结构外法向 $\mathbf n_s=-\mathbf n_a$。此时 $\partial p'/\partial n_a=+\rho_0\ddot{\mathbf u}_s\cdot\mathbf n_s$，节点载荷增加 $+\tfrac{A_f}{2}\,\ddot{\mathbf u}_s\cdot\mathbf n_s$。

</div>

---

## A14. 含流吸收边界与指定声压（教材5.4.3）

出射特征（$U_n+c_0>0$）给出
$$
p'_n=-\frac{p'_t}{c_0(1+M_n)},\qquad M_n=\mathbf M\cdot\mathbf n.
$$

把 $\nabla p'=\mathbf n p'_n+\nabla_tp'$ 代入完整通量：
$$
\begin{aligned}
\rho_0q_n
&=[(\mathsf I-\mathbf M\otimes\mathbf M)(\mathbf n p'_n+\nabla_tp')]\cdot\mathbf n\\
&=(1-M_n^2)p'_n-M_n(\mathbf M\cdot\nabla_tp').
\end{aligned}
$$

再代入特征关系并移入左端：
$$
\boxed{C_{aa}^{b,f}=\frac{A_f}{2}\frac{1-M_n^2}{\rho_0c_0(1+M_n)}},
$$
$$
\boxed{K_{ab}^{b,f}=+\frac{A_f}{2}\frac{M_n}{\rho_0}\mathbf M\cdot\nabla_tN_b(\mathbf x_f)}.
$$

**自检：** $M_n=0$ 时切向刚度消失并回到静止吸收边界；$|M_n|<1$ 时阻尼为正。斜向平均流下只保留法向项会漏掉角区反射来源之一。

<div class="box tiny">

**指定声压** $p'=\overline p'_b$ 通过自由度消去施加。边界条件必须进入与其物理含义相同的通量项，不能只在每步结束后覆盖节点值。

</div>

---

## A15. 声源项：从控制方程到节点载荷（教材5.5.1—5.5.2）

保留质量源 $q$（体积注入率）和作用在**流体**上的体积力 $\mathbf f$：

$$
\frac{\mathcal D_0p'}{\rho_0c_0^2}+\nabla\cdot\mathbf u'=q,\quad
\rho_0\mathcal D_0\mathbf u'=-\nabla p'+\mathbf f
\;\Longrightarrow\;
\boxed{\frac{\mathcal D_0^2p'}{\rho_0c_0^2}-\nabla\cdot\frac{\nabla p'}{\rho_0}
=\underbrace{\mathcal D_0q}_{\text{单极子}}\underbrace{-\nabla\cdot\frac{\mathbf f}{\rho_0}}_{\text{偶极子}}\equiv\mathcal S}.
$$

<div class="columns small">
<div class="card">

**控制体积分**
$$
F_a^{S}=\int_{\Omega_a}\mathcal S\,d\Omega.
$$
点源不能只放到单个节点上，否则支撑宽度随 $h$ 变化，无法做网格收敛。

</div>
<div class="card">

**归一化高斯核**（固定宽度 $\sigma$）
$$
\gamma_a=e^{-|\mathbf x_a-\mathbf x_0|^2/2\sigma^2},\quad
G_a=\frac{\gamma_a}{\sum_bV_b\gamma_b}.
$$
$\sum_aV_aG_a=1$ 在任意网格上精确成立。

</div>
</div>

<div class="box tiny">

$\sigma$ 宜不小于网格尺寸、远小于波长。单极子来自非定常质量注入，偶极子来自非定常外力（全域积分为零）；湍流应力对应的四极子本项目未实现。

</div>

---

## A16. 单极子与流致偶极子：源强也要离散守恒（教材5.5.3—5.5.4）

<div class="columns small">
<div class="card">

**单极子** $\mathcal S=s(t)\,G_\sigma(\mathbf x-\mathbf x_0)$
$$
F_a(t)=s(t)\,V_aG_a,\qquad\sum_aF_a=s(t).
$$
$$
s(t)=A\,r(t)\sin(2\pi ft+\varphi),
$$
$r(t)$ 是余弦启动斜坡，避免突然加载产生宽频瞬态。总源强与网格无关。

</div>
<div class="card">

**流致偶极子**（$\mathbf F_b$ 为**物体**所受脉动力）
$$
\mathcal S=\frac{1}{\rho_0}\mathbf F_b\cdot\nabla G_\sigma,
\qquad
\mathbf w_a=\frac{V_a}{\rho_{0a}}\nabla G_\sigma(\mathbf x_a).
$$
**零单极子修正**
$$
\boxed{\mathbf w_a\leftarrow\mathbf w_a-V_aG_a\sum_b\mathbf w_b},
$$
$$
F_a(t)=r(t)\,\mathbf w_a\cdot\mathbf F_b(t).
$$

</div>
</div>

<div class="warm small">

网格截断或非对称采样会留下 $\sum_a\mathbf w_a\ne\mathbf 0$，相当于混入虚假单极子。修正后 $\sum_a\mathbf w_a=\mathbf 0$，保持纯偶极子指向性。$\mathbf F_b(t)$ 应事先扣除时均值。

</div>

---

## A17. 正三角形色散：从平面波到 CFL（教材5.6.1—5.6.2）

静止均匀介质、正三角形网格。正三角形六邻点中心差分模板为
$$
\frac{p_{i,j}^{n+1}-2p_{i,j}^n+p_{i,j}^{n-1}}{\Delta t^2}
=\frac{2c_0^2}{3\Delta x^2}\left(\sum_{q=1}^{6}p_q^n-6p_{i,j}^n\right).
$$

代入 $p_{i,j}^n=\widehat p_a e^{\mathrm i(\omega n\Delta t-k_xx_i-k_yy_j)}$：
$$
\boxed{\sin^2\frac{\omega\Delta t}{2}
=\frac{c_0^2\Delta t^2}{6\Delta x^2}
\left[8-\left(2\cos\frac{k_x\Delta x}{2}+\cos\frac{\sqrt3k_y\Delta x}{2}\right)^2
+\cos^2\frac{\sqrt3k_y\Delta x}{2}\right]}.
$$

稳定要求所有可解析波数右端不超过1；括号最大值为9，因此
$$
\boxed{\frac{c_0\Delta t}{\Delta x}\le\sqrt{\frac23}\approx0.8165}.
$$

含流时有效传播速度还应包括 $c_0+|\mathbf u_0|$；一般畸变网格最好估计实际离散算子谱范围。

---

## A18. 真实声能：由一阶方程直接构造守恒律（教材5.6.3）

将连续方程乘 $p'$，动量方程点乘 $\mathbf u'$，再相加：
$$
\frac{p'p'_t}{\rho_0c_0^2}+\rho_0\mathbf u'\cdot\mathbf u'_t
+p'\nabla\cdot\mathbf u'+\mathbf u'\cdot\nabla p'=0.
$$

利用乘积法则 $p'\nabla\cdot\mathbf u'+\mathbf u'\cdot\nabla p'=\nabla\cdot(p'\mathbf u')$：
$$
\boxed{\frac{\partial}{\partial t}
\left(\frac{p'^2}{2\rho_0c_0^2}+\frac12\rho_0|\mathbf u'|^2\right)
+\nabla\cdot(p'\mathbf u')=0}.
$$

全域积分后：
$$
\frac{dE_a}{dt}=-\int_{\partial\Omega_a}p'\mathbf u'\cdot\mathbf n_a\,d\Gamma
=\int_{\Gamma_{sa}}p'\dot{\mathbf u}_s\cdot\mathbf n_s\,d\Gamma.
$$

<div class="warm small">

这说明 $E_a$ 的变化等于边界声功率。无阻尼、无外加功的封闭固声系统才有 $E_s+E_a=\text{const}$。二阶声压方程的广义二次范数量纲不同，不能直接替代这里的真实声能。

</div>

---

## A19. 相位误差、完整流程与分层验证（教材5.6.3—5.6.5）

<div class="columns small">
<div class="card">

**CFL 只回答稳定，不回答准确**
$$
N_\lambda=\frac{2\pi}{kh},\qquad
e_p=\frac{\omega_h}{kc_{\mathrm{ph}}}-1,\qquad
\Delta\varphi\approx(\omega_h-\omega)T.
$$

低阶格式可先用 $N_\lambda\ge10\text{–}15$，再根据传播距离和相位误差增加分辨率。含流时分母应使用 $c_0+\mathbf u_0\cdot\hat{\mathbf k}$。

归一化残差：
$$
\eta_R=\frac{\|\mathbf F-\mathsf M\ddot{\mathbf p}-\mathsf C\dot{\mathbf p}-\mathsf K\mathbf p\|_2}{F_{\mathrm{ref}}}.
$$

</div>
<div class="card">

**完整求解与验证顺序**
1. 几何闭合、雅可比、单位分解；
2. 装配 $\mathsf M,\mathsf C,\mathsf K,\mathbf F$ 并检查内部通量；
3. 施加边界、选择中心差分/Newmark/Helmholtz；
4. 背景 $(\rho_0,c_0,\mathbf M)$ 改变时重装系数；
5. 依次验证腔模态、平面波、阻抗、双介质、振动壁、点源、吸收和含流交叉项；
6. 分开做网格、时间步、传播距离和能量收敛。

</div>
</div>

<div class="warm tiny">

常见错误：把 $\mathsf C^{\mathrm{conv}}$ 当耗散；漏掉切向流交叉导数；二阶时间导数配一阶后差却仍称整体二阶；$\beta=0$ 时忽略非对角 $\mathsf C$；只用静止声速选含流时间步；只看“不发散”而不看相位和反射。

</div>

---

## 4. 数值求解：把连续波变成节点平衡

<div class="c55">
<div>

声压存于网格节点。每个节点的中位对偶控制体满足：

$$
\boxed{\mathsf M\ddot{\mathbf p}+\mathsf C\dot{\mathbf p}+\mathsf K\mathbf p=\mathbf F(t)}.
$$

- $\mathsf M$：可压缩“惯性”；
- $\mathsf C$：平均流混合项与边界阻尼；
- $\mathsf K$：压力梯度产生的恢复作用；
- $\mathbf F$：单极子、偶极子或振动壁输入。

网格加密时，保持每波长至少约 **10–15 个节点**作为起点。显式格式还需满足局部 CFL 稳定条件。

</div>
<div>

<img src="assets/median-dual-vs-fem.svg" alt="中位对偶控制体与FEM对比">

<div class="tiny box">

**FVM 与 FEM 的关系：** CST 三角形上两者逐系数等价；一般四边形上系数不同，但都可收敛。对偶 FVM 直接保持相邻控制体之间的通量成对抵消。

</div>
</div>
</div>

---

## 5. 时间推进与结果判据

<div class="columns">
<div class="card">

### 两种时间格式
- **中心差分**：三步显式形式，成本低，受 CFL 限制。
- **Newmark**：每步解有效刚度系统；$\beta=1/4,\gamma=1/2$ 为平均加速度法，适合隐式耦合。

两种格式都要从相容的 $p',\dot p',\ddot p'$ 初始状态起步。

</div>
<div class="card">

### 四类判据
1. **场误差**：相对 $L_2$ 与最大节点误差；
2. **波动误差**：相速度、频率、波长比和到达时刻；
3. **边界误差**：反射系数、透射系数、反射比；
4. **长期行为**：能量漂移、耦合迭代次数、网格收敛阶。

</div>
</div>

$$
E_a=\int_{\Omega_a}\left(\frac{p'^2}{2\rho_0c_0^2}+\frac12\rho_0|\mathbf u'|^2\right)\mathrm d\Omega.
$$

<div class="warm">

声压二阶方程的 $\tfrac12(\dot{\mathbf p}^{T}\mathsf M\dot{\mathbf p}+\mathbf p^{T}\mathsf K\mathbf p)$ 是广义二次范数，量纲不是结构机械能。做固声总能量检查时，必须用上面的真实物理声能 $E_a$。

</div>

---

## 6. 四种边界：用“反射多少”理解

| 边界 | 物理含义 | 离散实现与检查 |
|---|---|---|
| 刚性壁 `rigid` | 法向质点加速度为零 | 零法向通量；脉冲应近似全反射 |
| 振动壁 | 结构向介质输入法向加速度 $a_n$ | $\partial p'/\partial n=-\rho_0a_n$；形成 Neumann 载荷 |
| 有限阻抗 $Z$ | 边界既有运动也有反射 | $R=(Z-Z_0)/(Z+Z_0)$；$Z<Z_0$ 时反相 |
| 匹配吸收 `absorbing` | 让正入射平面波出域 | $Z=Z_0$ 时理想 $R=0$；含流时加入切向平均流项 |

<div class="columns small">
<div>

<img src="assets/acoustic-boundary.svg" alt="含流吸收边界示意图">

</div>
<div class="box">

固定声压和零梯度都不是普适的无反射条件。判断边界好坏要记录**入射脉冲到达前的波形与返回脉冲**，计算反射/入射峰值比。

</div>
</div>

---

<!-- _class: divider -->
<!-- _paginate: false -->

# 耦合只交换必要的量

## 流—声：背景介质与声源　固—声：压力与法向加速度　流—固：面力与位移

---

## 7. 流—声—固的三条耦合路径

![h:450 流场、结构与声场的三条耦合路径](../figures/chap8/fig8-01-coupling-overview.svg)

<div class="tiny box">

**读图顺序：** 先看箭头上的变量，再看方向。路径①是单向的体积型耦合；路径②和③是双向的界面型耦合，其中③还要移动流体网格。

</div>

---

## 8. 流—声耦合：背景流改变传播，脉动载荷产生声

<div class="columns">
<div class="card">

### 背景场映射
`SimpleSolver` 提供单元中心 $(\mathbf U,P,T,\rho_0)$，`InterfaceMapper` 将其传到独立声学网格：

$$
\mathbf M=\mathbf U/c_0,\qquad c_0(T)=\sqrt{\gamma RT}.
$$

声学求解器据此重装质量、刚度与平均流混合矩阵。

- 均匀流：下游相速度 $c_0+U$；
- 剪切流、温度梯度：声线发生折射；
- 非定常压力：体源 $-\dfrac{1}{\rho_0c_0^2}\dfrac{\partial^2P}{\partial t^2}$。

</div>
<div class="card">

### Curle 偶极子
把流体作用在紧致物体上的力 $\mathbf F_b(t)$ 扣除时均值，按高斯核分配到节点，并做零单极子修正：

$$
\mathbf w_a\leftarrow\mathbf w_a-V_aG_a\sum_b\mathbf w_b
\;\Longrightarrow\;\sum_a\mathbf w_a=\mathbf 0,
$$
$$
F_a(t)=r(t)\,\mathbf w_a\cdot\mathbf F_b(t).
$$

这避免网格截断把理想偶极子误变成额外单极子。

</div>
</div>

<div class="box">

典型计算顺序：**先收敛近场流场 → 提取背景量或力历史 → 映射到声学网格 → 推进声场 → 检查波长、指向性或折射。**

</div>

---

## 9. 固—声耦合：两个边界条件 + 一个收敛循环

取结构外法向 $\mathbf n_s$ 指向声学域：

$$
\boxed{\boldsymbol\sigma_s\mathbf n_s=-p'\mathbf n_s}
\qquad\text{声压推动结构；}
$$

$$
\boxed{\frac{\partial p'}{\partial n_s}=-\rho_0\ddot{\mathbf u}_s\cdot\mathbf n_s}
\qquad\text{结构加速度推动声波。}
$$

<div class="columns small">
<div>

**每个时间步的分区迭代**
1. 保存结构与声学在 $t_n$ 的完整状态；
2. 用当前声压回滚并推进结构，得到界面加速度；
3. 用该加速度回滚并推进声学，得到新界面声压；
4. 用 Aitken 更新界面声压 $p'_\Gamma$，检查声压残差；
5. 收敛后才接受 $t_{n+1}$。

</div>
<div class="box">

**能量检查**：结构对声场做功与声场对结构做功应相互抵消。非匹配网格上总力守恒总能保证，虚功共轭只在匹配或嵌套网格上精确，需检查能量漂移。

</div>
</div>

---

<!-- _class: divider -->
<!-- _paginate: false -->

# Track B · 多物理场耦合推导

## 教材第8章：通用分区方法 → 流—声 → 固—声 → 流—固与 ALE → 联合与实现 → 验证

---

## B1. 谁给谁什么：路径、记号与耦合策略（教材8.1）

| 路径 | 传递的量 | 传递方式 | 方向 |
|---|---|---|---|
| 流 → 声 | $\rho_0,c_0,\mathbf U_0$ 与声源 | 体积映射 | 单向 |
| 结构 ⇄ 声 | 法向加速度 ⇄ 声压载荷 $-p'\mathbf n_s$ | 界面映射 | 双向 |
| 流 ⇄ 结构 | 面力 $\boldsymbol\sigma_f\mathbf n_s$ ⇄ 位移和速度 | 界面映射 + 网格光顺 | 双向 |

<div class="columns small">
<div class="card">

**符号约定**
- $\mathbf n_f,\mathbf n_a$：流体域、声学域的**外**法向；
- $\mathbf n_s=-\mathbf n_f=-\mathbf n_a$；
- $P$ 是水动力压力，$p'$ 是声压；
- 结构表面受力 $\boldsymbol\sigma_f\mathbf n_s=(P\mathbf I-\boldsymbol\tau)\mathbf n_f$。

</div>
<div class="card">

**一个时间步内怎样交换**
- **单向**：只传一个方向，外迭代再多也不会变成双向；
- **松耦合**：每步交换一次，有时间滞后；
- **紧耦合**：反复交换直到界面残差收敛；
- **整体**：所有未知量放进一个方程组。

本课程代码采用**分区法**。

</div>
</div>

---

## B2. 界面方程与一个时间步的六步（教材8.2.1—8.2.2）

<div class="c55">
<div class="small">

$$
\tilde{\mathbf x}=\mathcal S_2(\mathcal S_1(\mathbf x))\equiv\mathcal H(\mathbf x),\qquad\mathbf r=\mathcal H(\mathbf x)-\mathbf x.
$$

界面变量 $\mathbf x$：流—固取位移 $\mathbf d_\Gamma$，固—声取声压 $p'_\Gamma$。

1. **保存**两个子域在 $t_n$ 的全部历史量（含网格）；
2. **预测** $\mathbf x^0$（取上一步收敛值）；
3. **回滚**到 $t_n$，以 $\mathbf x^k$ 推进子域1；
4. **传递**结果，推进子域2；
5. 得到 $\tilde{\mathbf x}$，算残差 $\mathbf r^k$；
6. $\|\mathbf r^k\|/\|\tilde{\mathbf x}\|<\varepsilon$ 则**接受**，否则松弛后回到第3步。

<div class="warm tiny">

**最容易漏掉回滚：** 每次内迭代都在重算同一个时间步，不回滚就把时间重复累加了。

</div>
</div>
<div>

![h:420 分区紧耦合一个时间步的流程](../figures/chap8/fig8-02-partitioned-time-step.svg)

</div>
</div>

---

## B3. 为什么来回交换会发散：附加质量与 Aitken（教材8.2.3—8.2.4）

<div class="c55">
<div class="small">

结构 $m_s$，流体惯性反力 $-m_a\ddot d$：$\;m_s\ddot d=F-m_a\ddot d$。松弛迭代的误差满足

$$
\boxed{e^{k+1}=[1-\omega(1+\mu)]\,e^k},\qquad\mu=m_a/m_s.
$$

- 收敛要求 $0<\omega<2/(1+\mu)$；不松弛时 $\mu>1$ 必发散；
- 与 $\Delta t$ 无关，**减小步长解决不了**。

固定松弛 $\mathbf x^{k+1}=\mathbf x^k+\omega\mathbf r^k$；Aitken 用最近两次残差自动估计 $\omega$：

$$
\omega_k=-\omega_{k-1}\frac{(\mathbf r^{k-1})^T(\mathbf r^k-\mathbf r^{k-1})}{\|\mathbf r^k-\mathbf r^{k-1}\|_2^2}.
$$

单自由度时一步得到最优值 $1/(1+\mu)$。

<div class="box tiny">

代码：每个时间步把 $\omega$ 重置为 `coupling_relaxation`，再限制在 $[0.05,1.0]$。

</div>
</div>
<div>

<img src="../figures/chap8/fig8-03-added-mass-relaxation.svg" alt="不同松弛策略的收敛历史（mu=2）">

</div>
</div>

---

## B4. 非匹配界面：力守恒地传，运动插值地传（教材8.2.5）

![h:265 非匹配界面的载荷分配与运动插值](../figures/chap8/fig8-04-interface-mapping.svg)

<div class="columns small">
<div class="card">

**载荷 → 结构节点**（按流体边归一化）
$$
\tilde L_{ij}=A_{f,j}\frac{L_{ij}}{\sum_{i'}L_{i'j}},
\quad
\mathbf F_a=\sum_{e_i\ni a}\sum_jN_a(\xi_{ij})\,\mathbf t_j\tilde L_{ij}h.
$$

</div>
<div class="card">

**运动 → 流体/声学界面**（投影后线性插值）
$$
\mathbf d(\mathbf x_f)=(1-\xi)\,\mathbf d_{a_1}+\xi\,\mathbf d_{a_2},
$$
速度、加速度用同一公式。

</div>
</div>

<div class="warm tiny">

**总力**在任意网格上守恒。力矩和虚功只在两侧界面几何重合时精确；虚功共轭 $\mathbf F_s=\mathbf H^T\mathbf F_f$ 只在匹配或嵌套网格上精确。流场 → 声场的体积映射（反距离加权）光滑但不严格守恒。

</div>

---

## B5. 什么时候算收敛（教材8.2.6）

耦合收敛不能只看某个子域自己的残差。一般判据取各界面量相对残差的最大值：

$$
\boxed{\eta_\Gamma=\max\left\{
\frac{\|\mathbf r_d\|}{d_{\mathrm{ref}}},
\frac{\|\mathbf r_t\|}{F_{\mathrm{ref}}},
\frac{\|\mathbf r_T\|}{T_{\mathrm{ref}}},
\frac{\|\mathbf r_q\|}{q_{\mathrm{ref}}}\right\}<\varepsilon}.
$$

<div class="columns small">
<div class="card">

**本项目的做法**
只迭代一个界面变量（位移或声压），要求
$$
\|\mathbf r^k\|/\|\tilde{\mathbf x}\|<\texttt{coupling\_tolerance},
$$
且至少迭代两次。

</div>
<div class="card">

**每个时间步结束还要查**
- 各子域自身残差；
- 界面总力（两侧之差）、总力矩、功率；
- 动网格的几何守恒与网格质量。

参考值要避免零位移、零载荷时除零。

</div>
</div>

---

## B6. 流声分解：从可压缩连续性方程得到源项（教材8.3.1—8.3.2）

可压缩连续与动量方程为
$$
\partial_t\rho+\partial_j(\rho u_j)=0,\qquad
\partial_t(\rho u_i)+\partial_j(\rho u_iu_j)=-\partial_ip+\partial_j\tau_{ij}+\rho b_i.
$$

声速来自热力学：$c^2=(\partial p/\partial\rho)_S$；理想气体才有 $c=\sqrt{\gamma p/\rho}$。低马赫分解：
$$
u_i=U_i+u_i',\qquad p=P+p',\qquad \rho=\rho_0+\rho',
$$
$$
f_i=\rho u_i-\rho_0U_i=\rho'(U_i+u_i')+\rho_0u_i'.
$$

<div class="columns small">
<div class="card">

**① 代入连续性方程**
利用 $\partial_iU_i=0$：
$$
\partial_t\rho'+\partial_if_i=0.
$$

**② 压力—密度时间关系**
快速扰动近似等熵，但总压含 $P(t)$：
$$
\partial_tp'+\partial_tP=c^2\partial_t\rho'.
$$

</div>
<div class="card">

**③ 得到水动力源项**
$$
\boxed{\frac1{c^2}\partial_tp'+\partial_if_i=-\frac1{c^2}\partial_tP}.
$$

$P$ 是不可压水动力压力，$p'$ 是声压。$P(t)$ 变化时不能始终直接令 $p'=c^2\rho'$，必须保留这个源项或一致的状态更新。

</div>
</div>

---

## B7. 二阶声学方程与两类声源（教材8.3.2）

静止均匀介质、小振幅时 $\mathbf f\approx\rho_0\mathbf u'$。对一阶连续性方程求时间导数，减去动量方程的散度：

$$
\boxed{\frac{1}{\rho_0c_0^2}\frac{\partial^2p'}{\partial t^2}-\nabla\cdot\left(\frac{1}{\rho_0}\nabla p'\right)
=\underbrace{-\frac{1}{\rho_0c_0^2}\frac{\partial^2P}{\partial t^2}}_{\mathcal S_P}}.
$$

<div class="columns small">
<div class="card">

**注意导数阶数**
一阶形式的源是 $\partial_tP$，二阶形式的源是 $\partial_{tt}P$，不可混用。$P$ 定常时回到经典波动方程——这是检查程序的基准。

有平均流时，左端用第5章的对流波动算子。

</div>
<div class="card">

**固体壁面声源（Curle 偶极子）**
$$
\mathcal S_D=\nabla\cdot\left(\frac{\mathbf F_b'(t)\,G_\sigma}{\rho_0}\right),
$$
$\mathbf F_b'$ 是流体作用在**物体**上的脉动合力（离散见 A16）。

</div>
</div>

<div class="warm small">

$\mathcal S_P$ 与 $\mathcal S_D$ 描述的物理过程有重叠，同一个声源不要用两种方式重复施加。强剪切、大马赫数、激波或显著熵波时分解不再可靠。

</div>

---

## B8. 流场向声学传什么（教材8.3.3）

![h:265 流场求解器向声学求解器传递的数据](../figures/chap8/fig8-05-flow-acoustic-pipeline.svg)

| 数据 | 从流场哪里来 | 配置项 |
|---|---|---|
| $\rho_0,\mathbf U_0$ | 单元中心密度、速度 | 总是传递 |
| $c_0$ | $\sqrt{\gamma RT}$ 或常数 | `temperature_sound_speed`、`sound_speed` |
| $\mathcal S_P$ | 单元压力的三层时间差分 | `pressure_rate_source_scale` |
| $\mathbf F_b'$ | 指定壁面的压力与黏性力积分 | `dipole_patch` 等 |

<div class="box tiny">

$\partial_{tt}P\approx(P^{n+1}-2P^n+P^{n-1})/\Delta t^2$，从第2个时间步起生效。`pressure_rate_source_scale` 名字含 “rate”，实际乘在**二阶**导数源项上。偶极子载荷要先扣除时均值。

</div>

---

## B9. 流—声耦合算法：单向，无需子迭代（教材8.3.4）

<div class="columns">
<div>

### 定常背景
`transient_flow = false`

```text
求解定常流场
传递 rho0、c0、U0（只做一次）
初始化声场并组装算子
对 n = 1 … N：
    声学推进一步
```

</div>
<div>

### 瞬态同步
`transient_flow = true`

```text
传递初始背景场
对 n = 1 … N（两场同一个 dt）：
  1. 流场推进一步
  2. 按设定间隔更新背景场
  3. 由 P 的三层历史算 S_P
  4. 积分壁面力并扣除均值
  5. 声学推进一步
  6. 更新 P 历史
```

</div>
</div>

<div class="box small">

没有反向作用，所以不需要松弛和内迭代。背景应代表时均流时，先在流场侧做时间平均。流场本身未收敛，由它得到的源项没有意义。

</div>

---

## B10. 人工边界：特征吸收边界与 Tam 条件（教材8.3.5）

**代码实现的是**第5.4节的吸收与出流特征边界（A13—A14）：垂直入射很好，斜入射和近场仍有反射。线性化 Euler 的法向特征速度为
$$
\lambda_1=U_n,\qquad \lambda_{2,3}=U_n\pm c.
$$

$U_n$ 携带涡波/熵波，$U_n\pm c$ 携带两类声波。亚声速出流不能对所有变量统一施加固定值或零梯度。

**Tam 型条件（本课程代码尚未实现）** 利用远场渐近波 $\phi\sim r^{-(d-1)/2}f(r-Vt)$，消去未知波形函数：
$$
\boxed{\left[\frac1{V(\theta)}\partial_t+\partial_r+\frac{d-1}{2r}\right]\phi=0,\qquad d=1,2,3}.
$$

- $d=1,2,3$ 的几何扩散系数分别为 $0,1/(2r),1/r$；
- 一种均匀平均流估计为 $V(\theta)=\mathbf U\cdot\mathbf e_r+c\sqrt{1-M^2\sin^2\theta}$；

<div class="warm tiny">

Tam–Webb DRP 空间格式用于降低数值色散，Tam 辐射/出流条件用于降低边界反射，两者是不同概念。该辐射速度依赖均匀平均流和远场假设，强非均匀近场不能机械套用。

</div>

---

## B11. PML：坐标伸缩与辅助变量（教材8.3.5，代码尚未实现）

频域 PML 将坐标导数伸缩为
$$
\partial_{x_i}\longrightarrow s_i^{-1}\partial_{x_i},
\qquad s_i=1+\frac{\sigma_i}{s_\omega\omega}.
$$

采用 $e^{-\mathrm i\omega t}$ 时取 $s_\omega=-\mathrm i$，使外行波指数衰减；$\sigma_i=0$ 时必须恢复内部声学方程。

为回到时域，引入辅助变量 $q_i$：
$$
\boxed{\partial_tq_i+\sigma_iq_i=\partial_{x_i}G'},
$$
并用 $q_i$ 的时间导数替代伸缩导数组合。辅助变量与主变量必须处于同一时间层。

吸收剖面与初始强度估计：
$$
\sigma_i=\sigma_{\max}\left(\frac{x_i-x_{i,0}}{L_i}\right)^m,
\qquad
\sigma_{\max}\approx-\frac{(m+1)c\ln R}{2L_i}.
$$

<div class="tiny box">

PML 需要附加层，Tam 通常不需要。显式二阶段 SSP-RK 为 $G'^*=G'^n+\Delta tR(G'^n)$，$G'^{n+1}=\tfrac12[G'^n+G'^*+\Delta tR(G'^*)]$。除声学 CFL 外还要检查最大 $\sigma_i$ 的稳定限制，并用更大域参考解测量真实反射，而不是只看“不发散”。

</div>

---

## B12. 选读①：声学动量与有限体积离散（教材8.3.6，代码未采用）

忽略黏性后，声学动量可整理为
$$
\boxed{\partial_tf_i+\partial_j[f_i(U_j+u_j')]
=-\partial_j(\rho_0U_iu_j')-\partial_ip'}.
$$

静止、均匀、小振幅且 $P$ 定常时，$f_i\approx\rho_0u_i'$，两式退化为
$$
\frac1{c^2}\partial_tp'+\nabla\cdot\mathbf f=0,\qquad
\partial_t\mathbf f=-\nabla p'
\quad\Longrightarrow\quad
\boxed{\frac1{c^2}p'_{tt}-\nabla^2p'=0}.
$$

对固定控制体 $V_P$ 积分连续性方程：
$$
\boxed{\frac{V_P}{c_P^2}\partial_tp'_P
+\sum_f\mathbf f_f\cdot\mathbf A_f
=-\frac{V_P}{c_P^2}\partial_tP_P}.
$$

<div class="box small">

时间项可用 BDF2：$\partial_t\phi|^{n+1}\approx(3\phi^{n+1}-4\phi^n+\phi^{n-1})/(2\Delta t)$。等步长系数不能直接用于变步长；长距离声传播还要用平面波试验评估对流格式的相位与幅值耗散，而不只看“高阶/TVD”名称。

</div>

---

## B13. 选读②：动量预测与 Rhie–Chow 插值（教材8.3.6）

用当前声压估计 $p'^*$ 预测声学动量：
$$
\boxed{A_P\mathbf f_P^*=\sum_{NB}A_{NB}\mathbf f_{NB}^*
-V_P\nabla p_P'^*+\mathbf S_P}.
$$

同位网格若把单元中心动量简单算术平均到面上，连续方程可能看不到棋盘状压力振荡。Rhie–Chow 插值加入两种压力梯度之差：
$$
\boxed{
\mathbf f_f^*=\overline{\mathbf f^*}_f
+D_f\left[\overline{\nabla p'^*}_f-(\nabla p'^*)_f^{1-\delta}\right],
\qquad D_f=\overline{(V/A_P)}_f}.
$$

<div class="columns small">
<div class="box">

**直观理解：** 插值梯度更光滑，直接由两侧中心构造的 $1$–$\delta$ 梯度能“看见”短波振荡。二者之差提供压力—动量耦合所需的面耗散。

</div>
<div class="warm">

**离散一致性：** 用于连续性方程的 $\mathbf f_f^*$ 必须就是这一插值结果；不能预测时用一种通量，压力修正时又换成另一种。

</div>
</div>

---

## B14. 选读③：声压修正方程（教材8.3.6）

令 $\mathbf f=\mathbf f^*+\mathbf f^c$、$p'=p'^*+p^c$。与流场 SIMPLE 一样，忽略邻点动量修正：
$$
A_P\mathbf f_P^c=-V_P\nabla p_P^c
\quad\Longrightarrow\quad
\mathbf f_P^c=-\frac{V_P}{A_P}\nabla p_P^c.
$$

代入离散声学连续性方程：
$$
\boxed{
\frac{V_P}{c_P^2}\partial_tp_P^c
-\sum_fD_f(\nabla p^c)_f\cdot\mathbf A_f
=-\sum_f\mathbf f_f^*\cdot\mathbf A_f
-\frac{V_P}{c_P^2}\partial_t(P_P+p_P'^*)}.
$$

右端是预测场的负声学质量残差。求解后：
$$
p'\leftarrow p'^*+\alpha_ap^c,\qquad \mathbf f\leftarrow\mathbf f^*+\mathbf f^c,
\qquad
\mathbf u'=\frac{\mathbf f-\rho'\mathbf U}{\rho_0+\rho'}.
$$

<div class="box tiny">

**每步循环：** 更新背景 $(\mathbf U,P,\rho_0,c)$ → 预测 $\mathbf f^*$ → Rhie–Chow 面通量 → 解 $p^c$ → 更新 $p',\mathbf f,\rho',\mathbf u'$ → 检查连续性、动量和状态关系。**本项目代码没有采用这一路线**，实际算例解二阶对流波动方程（B7—B9）。

</div>

---

## B15. 固—声：控制方程与两个界面条件（教材8.4.1—8.4.2）

![h:245 固声界面的法向与交换量](../figures/chap8/fig8-06-vibroacoustic-interface.svg)

$$
\frac{1}{c_0^2}\frac{\partial^2p'}{\partial t^2}-\nabla^2p'=q_a,
\qquad
\mathbf M_s\ddot{\mathbf d}+\mathbf C_s\dot{\mathbf d}+\mathbf K_s\mathbf d=\mathbf F_s.
$$

<div class="columns small">
<div class="card">

**力平衡（声 → 结构）**
$$
\boxed{\boldsymbol\sigma_s\mathbf n_s=-p'\mathbf n_s}
$$

</div>
<div class="card">

**运动连续（结构 → 声）**
$$
\boxed{\frac{\partial p'}{\partial n_s}=-\rho_0\ddot{\mathbf d}\cdot\mathbf n_s}
$$

</div>
</div>

<div class="warm tiny">

两个条件必须**同时**施加，只给结构加声压就退化成单向耦合。理想声学介质只约束法向运动。结构若还受背景压力，载荷应含 $P+p'$（预应力已单独计算时只保留扰动部分）。

</div>

---

## B16. 固声矩阵：为什么耦合项互为转置（教材8.4.3）

取结构外法向 $\mathbf n_s$ 指向声域：
$$
\boldsymbol\sigma_s\mathbf n_s=-p'\mathbf n_s,\qquad
\partial p'/\partial n_s=-\rho_0\ddot{\mathbf u}_s\cdot\mathbf n_s.
$$

定义 $\mathbf u_s=\mathbf N_s\mathbf d$、$p'=\mathbf N_a\mathbf p$ 和
$$
\boxed{\mathbf G=\int_\Gamma\mathbf N_s^T\mathbf n_s\mathbf N_a\,d\Gamma}.
$$

<div class="columns small">
<div class="card">

**① 声压对结构做虚功**
$$
\delta W_s=\int_\Gamma\delta\mathbf u_s^T(-p'\mathbf n_s)\,d\Gamma
=-\delta\mathbf d^T\mathbf G\mathbf p.
$$

故结构左端出现 $+\mathbf G\mathbf p$。

</div>
<div class="card">

**② 结构加速度进入声学自然通量**
由 $\mathbf n_a=-\mathbf n_s$，同一界面矩阵转置后进入声学方程：
$$
\boxed{
\begin{aligned}
\mathbf M_s\ddot{\mathbf d}+\mathbf C_s\dot{\mathbf d}+\mathbf K_s\mathbf d+\mathbf G\mathbf p&=\mathbf F_s,\\
\mathbf M_a\ddot{\mathbf p}+\mathbf C_a\dot{\mathbf p}+\mathbf K_a\mathbf p-\rho_0\mathbf G^T\ddot{\mathbf d}&=\mathbf Q_a.
\end{aligned}}
$$

</div>
</div>

转置关系保证界面功率相互抵消。代码把声学方程整体除以 $\rho_0$，直接把法向加速度作为边界通量注入；不同文献可把 $\rho_0$ 或符号并入 $\mathbf G$，实现时必须从自己的通量定义推导。

---

## B17. 附加质量与频域耦合系统（教材8.4.3）

不可压极限下 $\mathbf M_a\to0,\mathbf C_a=0$，且有压力释放边界使 $\mathbf K_a$ 可逆时，声学方程给出
$$
\mathbf p=\rho_0\mathbf K_a^{-1}\mathbf G^T\ddot{\mathbf d}.
$$

代回结构方程：
$$
\boxed{(\mathbf M_s+\mathbf M_{\mathrm{added}})\ddot{\mathbf d}+\mathbf C_s\dot{\mathbf d}+\mathbf K_s\mathbf d=\mathbf F_s},
$$
$$
\mathbf M_{\mathrm{added}}=\rho_0\mathbf G\mathbf K_a^{-1}\mathbf G^T\succeq0.
$$

**物理意义：** 这是 B3 中 $m_a$ 的离散对应物，使固有频率降低。可压缩时声腔也可能像弹簧使频率升高（B20）。

简谐假设 $\mathbf d,\mathbf p\propto e^{\mathrm i\omega t}$ 给出
$$
\boxed{
\begin{bmatrix}
\mathbf K_s+\mathrm i\omega\mathbf C_s-\omega^2\mathbf M_s&\mathbf G\\
\omega^2\rho_0\mathbf G^T&\mathbf K_a+\mathrm i\omega\mathbf C_a-\omega^2\mathbf M_a
\end{bmatrix}
\begin{bmatrix}\widehat{\mathbf d}\\\widehat{\mathbf p}\end{bmatrix}
=\begin{bmatrix}\widehat{\mathbf F}_s\\\widehat{\mathbf Q}_a\end{bmatrix}}.
$$

该系统通常非对称且可能病态，需要变量缩放、合适的稀疏直接/迭代法和块预条件；不能只比较结构真空模态与声学刚壁模态。

---

## B18. 固—声耦合算法：隐式 Newmark + Aitken（教材8.4.4）

`coupling_type = structure_acoustic`：结构与声学都用隐式 Newmark，按 B2 的六步展开。

```text
对每个时间步 n → n+1：
  保存结构 (d, v, a) 与声学 (p, p_t, p_tt, 质点速度)
  p_Γ ← 上一步的界面声压；重置 Aitken
  对 k = 1, 2, …：
    两个求解器回滚到 t_n
    结构载荷 = 声学面上的 p_Γ·n_a（= -p_Γ·n_s），守恒映射到结构节点
    结构推进一步 → 界面节点加速度
    插值到声学面心，取声学内法向分量 a_in = -a·n_a
    a_in 作为振动壁面通量，声学推进一步 → 新界面声压 p~
    r = p~ - p_Γ；Aitken 更新 p_Γ
    若 k ≥ 2 且 ‖r‖/‖p~‖ < coupling_tolerance：退出
  记录能量和界面功
```

<div class="box small">

界面变量是声压 $p'_\Gamma$。问题是线性的、附加质量比通常不大，实测每步只需 3—5 次迭代。

</div>

---

## B19. 显式固声推进与各自 CFL（教材8.4.5）

结构用半时间层速度：
$$
\begin{aligned}
\mathbf a_s^n&=\mathbf M_s^{-1}(\mathbf F_s^n-\mathbf G\mathbf p^n-\mathbf C_s\mathbf v_s^{n-1/2}-\mathbf K_s\mathbf d_s^n),\\
\mathbf v_s^{n+1/2}&=\mathbf v_s^{n-1/2}+\Delta t_s\mathbf a_s^n,\qquad
\mathbf d_s^{n+1}=\mathbf d_s^n+\Delta t_s\mathbf v_s^{n+1/2}.
\end{aligned}
$$

无阻尼声学用中心差分：
$$
\boxed{\mathbf p^{n+1}=2\mathbf p^n-\mathbf p^{n-1}
+\Delta t_a^2\mathbf M_a^{-1}(\mathbf Q_a^n-\mathbf K_a\mathbf p^n+\rho_0\mathbf G^T\mathbf a_s^n)}.
$$

$$
Co_a=\frac{c\Delta t_a}{h_{\mathrm{eff}}}\le Co_{\max}.
$$

<div class="tiny box">

二维规则网格参考上限：声学三角形 $\sqrt{2/3}$、四边形1；结构纵波三角形 $1/\sqrt2$、四边形1。真实上限还依赖质量集中、时间格式、网格和耦合方式。结构波速与声速不同，两个域的最佳步长通常不同；稳定不等于精确：线性单元通常每个波长至少需要约10个节点。

</div>

---

## B20. 一维柱—腔精确频散方程（教材8.4.6）

左端固支弹性柱 $x\in[-L_s,0]$ 与右端刚壁声腔 $x\in[0,L_a]$ 在 $x=0$ 耦合。简谐位移和声压可写为
$$
u_s=A\sin\frac{\omega(x+L_s)}{c_s},\qquad
p'=B\cos\frac{\omega(L_a-x)}{c_a}.
$$

它们已满足左端固支和右端刚壁。界面还需两个条件：
$$
\sigma_s(0)=-p'(0),\qquad \mathrm i\omega u_s(0)=u'_a(0).
$$

代入 $c_s,Z_s=\rho_sc_s$ 与 $c_a,Z_a=\rho_ac_a$，消去幅值比 $A/B$，得到
$$
\boxed{Z_s\cot\frac{\omega L_s}{c_s}+Z_a\cot\frac{\omega L_a}{c_a}=0}.
$$

<div class="box small">

它直接来自界面力平衡和速度连续，可作精确基准。声腔末端改为压力释放时，第二项换成 $-Z_a\tan(\omega L_a/c_a)$。

对刚壁声腔：$\omega L_a/c_a<\pi/2$ 时像**弹簧**（频率升高）；$\pi/2<\omega L_a/c_a<\pi$ 时像**质量**（频率降低）。

</div>

---

## B21. 流—固：界面条件与 ALE 方程（教材8.5.1—8.5.2）

界面运动连续与力平衡（$\mathbf x_g$ 为界面网格点）：

$$
\mathbf x_g=\mathbf x_{g,0}+\mathbf d,\qquad\mathbf u_f=\dot{\mathbf d},\qquad
\boldsymbol\sigma_s\mathbf n_s=\boldsymbol\sigma_f\mathbf n_s,\quad\boldsymbol\sigma_f=-P\mathbf I+\boldsymbol\tau.
$$

网格节点以速度 $\mathbf u_g$ 运动时：

$$
\frac{d}{dt}\int_{V(t)}\rho\,dV+\oint_{\partial V(t)}\rho(\mathbf u-\mathbf u_g)\cdot\mathbf n\,dS=0,
$$
$$
\frac{d}{dt}\int_{V(t)}\rho\mathbf u\,dV+\oint_{\partial V(t)}\rho\mathbf u(\mathbf u-\mathbf u_g)\cdot\mathbf n\,dS
=\oint_{\partial V(t)}\boldsymbol\sigma_f\mathbf n\,dS+\int_{V(t)}\rho\mathbf b\,dV.
$$

<div class="box small">

与固定网格只差两处：对流通量用**相对速度**，时间项保留变化的控制体体积。物理速度边界条件不变。结构载荷取总应力，不能丢掉黏性力。

</div>

---

## B22. 几何守恒律：网格通量来自扫过体积（教材8.5.3）

![h:270 流固界面交换量与网格面扫过面积](../figures/chap8/fig8-07-fsi-interface-and-gcl.svg)

均匀来流在任意网格运动下应保持不变，离散上要求

$$
\boxed{\frac{V_P^{n+1}-V_P^n}{\Delta t}=\sum_{f}\frac{\delta V_f^{n+1}}{\Delta t}},
\qquad
\delta V_f^{n+1}=\tfrac12(\mathbf x_1^{n+1}-\mathbf x_0^n)\times(\mathbf x_1^n-\mathbf x_0^{n+1}).
$$

BDF2 的时间项是 $(3V^{n+1}-4V^n+V^{n-1})/2\Delta t$，网格通量要配套：$\dot V_f=(3\,\delta V_f^{n+1}-\delta V_f^n)/2\Delta t$。

<div class="warm tiny">

不能用某一时刻的网格速度乘面积代替扫过体积；违反 GCL 时即使位移很小也会产生虚假质量源和压力振荡。

</div>

---

## B23. 网格光顺与流—固耦合算法（教材8.5.4—8.5.5）

<div class="c45">
<div class="small">

**加权拉普拉斯光顺**
$$
\Delta\mathbf x_n=\frac{\sum_mw_{nm}\Delta\mathbf x_m}{\sum_mw_{nm}},
\quad w_{nm}=\frac{1}{\ell_{nm}^2}.
$$

- $\ell_{nm}$：参考网格边长，小单元更“硬”；
- 每次从参考网格出发，避免变形累积；
- 边界可固定、滑移或由结构给定。

更新后检查负体积、扭曲与 GCL。

</div>
<div>

```text
保存流场（含网格、体积、扫过体积）与结构状态
d_Γ、u_Γ ← 上一步收敛值；重置 Aitken
对 k = 1, 2, …：
  回滚到 t_n（k ≥ 2）
  按 d_Γ 光顺网格 → 扫过体积 → 网格通量
  u_Γ 设为流固壁面速度
  流场推进一步（若干 SIMPLE 迭代）
  面力 (P I - τ)·n_f → 结构节点力
  结构 Newmark 推进一步
  界面位移插值到流体节点得 d~，r = d~ - d_Γ
  Aitken 更新 d_Γ；u_Γ 用同一 ω 松弛
  若 k ≥ 2 且 ‖r‖/‖d~‖ < 容差：退出
确认流场时间步
```

</div>
</div>

<div class="box tiny">

定常模式是同一个循环，两个子域解定常方程、不需回滚。同时做流声分解时，结构载荷压力应为 $P+p'$；可压缩求解的压力已含 $p'$ 时不能再叠加。

</div>

---

## B24. 三场联合与多速率推进（教材8.6.1—8.6.2）

<div class="columns small">
<div class="card">

**三场时间步**（代码**没有**现成的三场模式）

```text
进入 [t_n, t_(n+1)]
  内层迭代（流—固强耦合）
    动网格 → 流场 → 面力 → 结构 → 松弛
  直到界面位移收敛
  流 → 声：背景场与声源
  声场推进，壁面加速度取结构收敛值
  声压反作用不可忽略时，并入内层迭代
确认时间层
```

$$
\mathbf F_\Gamma=\int_\Gamma[-(P+p')\mathbf n_s+\boldsymbol\tau\mathbf n_s]\,d\Gamma.
$$

</div>
<div class="card">

**多速率** $\Delta t_{\mathrm{sync}}=m\,\Delta t_{\mathrm{sub}}$

步长小的子域走 $m$ 步，对方数据用时间基函数插值：
$$
\phi(t)\approx\sum_\ell\phi_\ell L_\ell(t).
$$

- 每个子域各自满足稳定性与精度；
- 同步时刻对齐，不用尚未算出的值；
- 力与加速度的时间平均要保持界面功一致；
- 与统一小步长结果对比。

本课程代码目前各子域用同一步长。

</div>
</div>

---

## B25. 代码结构与算例配置（教材8.6.3）

```text
CoupledSolver (physics = coupled)：读取配置，组织时间步与内迭代
  ├─ 子域求解器：Simple / SolidHeat / Elastic / Acoustic / Neutron
  ├─ InterfaceMapper：载荷映射、节点与面心插值、体积映射、网格光顺
  └─ AitkenRelaxation：界面变量动态松弛
```

| `coupling_type`（别名） | 内容 | 章节 |
|---|---|---|
| `flow_acoustic`（`aeroacoustic`） | 流—声 | 8.3 |
| `structure_acoustic`（`vibroacoustic`） | 固—声 | 8.4 |
| `flow_structure`（`fsi`） | 流—固 | 8.5 |
| `ale_gcl`（`gcl`） | 动网格自由流保持检验 | 8.5 |
| `flow_heat`（`cht`）、`flow_heat_structure`（`ftsi`） | 共轭传热、流—热—固 | 第7章 |
| `neutron_flow_heat_msr`（`msr`）、`…_pwr`（`pwr`） | 核—热—流 | 第9章 |

<div class="box small">

每个子域仍能独立运行；耦合层只通过少量接口交互：读取面力或场量、设置边界运动/载荷/背景场、保存与回滚状态。

</div>

---

## B26. 分层验证与 4 组 ALE/FSI 算例（教材8.7.1、8.7.4）

单物理场 → 网格运动（GCL） → 界面传递 → 两场耦合 → 复杂系统（收敛性研究）。

| 算例 | 验证内容 | 当前结果 |
|---|---|---|
| `complex_ale_gcl_freestream` | 体积变化超过30%时的 BE/BDF2 自由流保持 | 速度误差 $2.29$ / $3.61\times10^{-14}$；质量不平衡 $5.55\times10^{-17}$ |
| `ale_channel_fsi` | 非匹配弹性通道、一维压缩解对照 | 最大位移 11.06 mm；压降 3.593→3.587 Pa；总力误差 0.00；7次迭代 |
| `complex_fsi_cavity_transient_ale` | 30步弹性底腔、回滚与 GCL（**无参考解**） | 最大位移峰值 0.7032 mm（末步 0.7016 mm）；步均 7.8 次 |
| `complex_fsi_baffle_bending` | 三面非匹配悬臂折板、迎/背风面区分 | 端部 75.87 mm（梁估算 84.86 mm）；总力误差 0.00；网格无翻转 |

![h:240 通道内悬臂折板的流固耦合](../figures/chap8/res8-fsi-baffle.svg)

---

## B27. 后处理、能量与常见错误（教材8.8）

$$
\mathrm{SPL}=20\log_{10}\frac{p_{\mathrm{rms}}}{p_{\mathrm{ref}}},
\qquad
\mathcal P_{a\leftarrow s}=\int_\Gamma p'\,\dot{\mathbf d}\cdot\mathbf n_s\,d\Gamma.
$$

<div class="tiny">

| 类别 | 错误 | 正确做法 |
|---|---|---|
| 物理量 | 把 $P$ 当声压，或重复加载总压力 | 区分 $P$ 与 $p'$ |
| 流—声 | 非定常 $P$ 下仍用 $p'=c_0^2\rho'$；一、二阶源项混用 | 见 B6、B7 |
| 流—声 | 偶极子载荷未扣均值；两类声源重复施加 | 扣时均力；只选一种源模型 |
| 声学数值 | 一阶迎风长距离传播；零梯度当无反射 | 做色散与反射测试 |
| 界面 | 只对压力插值，不查总力、力矩和功 | 守恒映射并检查 |
| 固—声 | 漏掉加速度边界；法向符号反了 | 见 B15 |
| 动网格 | 网格速度不满足 GCL | 扫过体积 + 自由流试验 |
| 迭代 | 不回滚；发散只减步长；只看子域残差 | 同层重算、松弛、查界面残差 |
| 验证 | 只展示云图 | 网格、时间步收敛与守恒 |

</div>

<div class="box tiny">

$p_{\mathrm{ref}}$：空气 $20\,\mu$Pa，水 $1\,\mu$Pa。无外功、无阻尼的固声系统 $E_s+E_a$ 守恒，能量漂移往往比位移误差更早暴露问题；吸收边界带走的能量是物理出流。

</div>

---

## B28. 教材章节—幻灯片对应表

| 教材范围 | 本讲义 | 教材范围 | 本讲义 |
|---|---|---|---|
| 5.1 控制方程与变量 | A1—A4 | 8.1—8.2 通用分区方法 | B1—B5 |
| 5.2 中位对偶 FVM | A4—A9 | 8.3 流—声耦合 | B6—B14 |
| 5.3 时间积分与频域 | A10—A12 | 8.4 固—声耦合 | B15—B20 |
| 5.4 边界条件 | A13—A14 | 8.5 流—固与 ALE | B21—B23 |
| 5.5 声源项 | A15—A16 | 8.6 联合与工程实现 | B24—B25 |
| 5.6 稳定性、色散与验证 | A17—A19 | 8.7—8.8 验证与检查 | B26—B27、第11—23节 |

<div class="box">

建议顺序：先走通 Track A（单个声场怎样离散），再看 B1—B5（任何耦合都一样的部分），最后按流—声 → 固—声 → 流—固逐个阅读。

</div>

---

<!-- _class: divider -->
<!-- _paginate: false -->

# 40组计算逐项读懂

## 每组都回答：怎样算？与什么比？得到什么？

---

## 10. 算例地图与复现命令

| 组别 | 数量 | 算例范围 | 主要命令 |
|---|---:|---|---|
| 基础与扩展独立声学 | 17 | 腔体、平面波、斜波、吸收/硬壁 | `make validate-acoustic` |
| 同网格 FVM/FEM 对比 | 8 | 腔体、行波、对流、斜波、吸收 | 同上 |
| 复杂独立声学 | 8 | 阻抗、双介质、活塞、单极子辐射 | 同上 |
| 圆柱风鸣音 | 1 | 涡街力历史 $\to$ Curle 声辐射 | `make cylinder-aeolian` |
| 流声耦合 | 4 | 均匀流、剪切流、热折射、斜流吸收 | `make validate-coupling` / `make validate-coupling-complex` |
| 固声耦合 | 2 | 一维柱—腔、二维板—腔 | 同上两组命令 |

<div class="box small">

计数口径：33 组独立声学包含 17 个基础/扩展运行、8 个 FEM 对比运行和 8 个复杂运行。`two_medium` 是一次计算输出反射与透射两类指标，因此只计一次。

</div>

---

## 11. 刚性腔体：6组计算

解析模态给定为 $p'=\cos(2\pi x)\cos(\pi y)\cos(\omega t)$，四壁刚性。改变网格和时间格式，比较 $t=\sqrt2$ 时的全场。

| 算例 | 怎样计算 | 当前结果 |
|---|---|---|
| `cavity_coarse` | 混合网格，231节点/300单元 | $L_2=1.1486\%$；能量漂移 $7.03\times10^{-5}$ |
| `cavity_medium` | 网格加密，861/1200 | $L_2=0.29649\%$；观测阶 $1.954$ |
| `cavity_fine` | 再加密，3321/4800 | $L_2=0.06281\%$；阶 $2.239$；频率差 $-0.0604\%$ |
| `cavity_triangles` | 同规模纯 CST 三角形，861/1600 | $L_2=0.32512\%$；为 FVM/FEM 等价性基准 |
| `cavity_quadrilaterals` | 同节点数纯 Q4，861/800 | $L_2=0.10548\%$ |
| `cavity_newmark` | 中网格改用隐式 Newmark | $L_2=0.28092\%$；能量漂移 $1.33\times10^{-7}$ |

![h:265 腔体模态网格收敛](../../validation/figures/acoustic_cavity_convergence.svg)

---

## 12. 平面波与轴向对流波：6组计算

静止波满足 $c_{\mathrm{ph}}=1$；轴向平均流 $M_x=0.3$ 时，右行波精确相速度为 $1.3$。

| 算例 | 网格尺度 $h$ | $L_2$ 误差 | 细网格/当组相速度或阶 |
|---|---:|---:|---|
| `plane_coarse` | 0.05 | 1.6906% | $c_h=0.995496$ |
| `plane_medium` | 0.025 | 0.42118% | 阶 $2.005$；$c_h=0.998856$ |
| `plane_fine` | 0.0125 | **0.10500%** | 阶 $2.004$；$c_h=0.999696$ |
| `convected_coarse` | 0.05 | 3.9542% | $c_h=1.288299$ |
| `convected_medium` | 0.025 | 0.97716% | 阶 $2.017$；$c_h=1.296556$ |
| `convected_fine` | 0.0125 | **0.24391%** | 阶 $2.002$；$c_h=1.299116$ |

<div class="box">

读法：两套误差都约为二阶下降；对流组相速度趋近 **1.3**，说明混合时间项和二阶马赫数项共同恢复了正确的随流传播。

</div>

---

## 13. 斜向对流波、吸收与硬壁：5组计算

<div class="c55">
<div class="tiny">

斜波取 $\mathbf U=(0.2,-0.1)$，波方向 $(0.8,0.6)$，精确相速度 $1.04$。

| 算例 | 计算与结果 |
|---|---|
| `oblique_coarse` | $h=0.1$；$L_2=8.9726\%$；$c_h=1.038979$ |
| `oblique_medium` | $h=0.05$；$L_2=2.1922\%$；阶 $2.033$ |
| `oblique_fine` | $h=0.025$；$L_2=0.54936\%$；阶 $1.997$；$c_h=1.039957$ |
| `absorbing` | 高斯脉冲到匹配吸收出口；反射/入射峰值比 **0.234999%** |
| `rigid` | 同一脉冲到刚性出口；反射比 **99.5585%**，作为对照 |

</div>
<div>

![h:280 斜向对流行波](../../validation/figures/acoustic_oblique_contour.svg)

![h:210 吸收与硬壁反射对比](../../validation/figures/acoustic_absorption_history.svg)

</div>
</div>

---

## 14. 同网格 FVM/FEM：8组对比计算

每组在相同网格上分别运行节点中位对偶 FVM 与 $P_1/Q_1$ Galerkin FEM；比较全场 $L_2$ 和最大节点压力差。

| 对比算例 | FVM $L_2$ | FEM $L_2$ | 直接结论 |
|---|---:|---:|---|
| `cavity_medium` | 0.29649% | 0.35218% | 混合网格系数不同 |
| `cavity_triangles` | 0.325118% | 0.325118% | 最大节点差 $1.00\times10^{-13}$，CST 等价 |
| `cavity_quadrilaterals` | 0.10548% | 0.11899% | Q4 上系数不同 |
| `cavity_newmark` | 0.28092% | 0.33895% | 隐式格式下比较同样成立 |
| `plane_medium` | 0.42118% | 0.42132% | 静止波结果很接近 |
| `convected_medium` | 0.97716% | 0.97733% | 平均流下结果很接近 |
| `absorbing` | 2.05364% | 2.05392% | 反射比分别 0.234999% / 0.234994% |
| `oblique_medium` | 2.19223% | 2.46688% | 斜波下差异更明显 |

<div class="tiny box">

这 8 组用于验证**离散算子本身**，不要把它们当成 8 种不同物理问题。

</div>

---

## 15. 有限阻抗边界：2组计算

同一高斯脉冲传播到阻抗出口，理论有符号反射系数

$$
R=\frac{Z-\rho_0c_0}{Z+\rho_0c_0}.
$$

<div class="columns">
<div class="card">

### `impedance_high_z`
- 设置：$Z=3\rho_0c_0$，边界比介质更“硬”；
- 理论：$R=+0.5$，同相反射；
- 数值：$R=+0.494691$；
- 相对误差：**1.062%**。

</div>
<div class="card">

### `impedance_low_z`
- 设置：$Z=0.5\rho_0c_0$，边界更“软”；
- 理论：$R=-1/3$，反相反射；
- 数值：$R=-0.333045$；
- 相对误差：**0.0864%**。

</div>
</div>

![h:235 高低阻抗边界反射历史](../../validation/figures/acoustic_impedance_history.svg)

---

## 16. 双介质界面：1组计算，两类系数

`two_medium` 在 $x=2$ 处连接 $(\rho_1,c_1,Z_1)=(1,1,1)$ 与 $(\rho_2,c_2,Z_2)=(2,1.5,3)$。界面无需另加经验条件，由两侧通量自然连续。

<div class="c55">
<div>

$$
R=\frac{Z_2-Z_1}{Z_2+Z_1}=0.5,
\qquad
T=\frac{2Z_2}{Z_1+Z_2}=1.5.
$$

| 输出指标 | 数值 | 理论 | 差异 |
|---|---:|---:|---:|
| `two_medium_reflection`：$R$ | 0.497772 | 0.500000 | 0.446% |
| `two_medium_transmission`：$T$ | 1.497081 | 1.500000 | 0.195% |
| 透射波到 $x=3$ 的时刻 | 1.6750 s | 1.6667 s | 0.50% |

<div class="tiny box">

$T>1$ 不违反能量守恒：$R,T$ 是**压力幅值**系数，能量还要结合两种介质的阻抗计算。

</div>
</div>
<div>

![h:370 双介质反射透射波形](../../validation/figures/acoustic_two_medium_history.svg)

</div>
</div>

---

## 17. 振动活塞：3组网格计算

左端活塞给定向内法向加速度 $a_n=2\pi\cos(2\pi t)$，右端吸收。理论行波为 $p'=\sin[2\pi(t-x)]$。

| 算例 | 混合网格 | 全场行波 $L_2$ | 最大节点误差 | 观测阶 |
|---|---|---:|---:|---:|
| `piston_coarse` | $40\times8$ | 26.884% | 0.50120 | — |
| `piston_medium` | $80\times16$ | 6.4450% | 0.11229 | 2.061 |
| `piston_fine` | $160\times32$ | **1.59382%** | 0.02781 | 2.016 |

![h:325 振动活塞行波剖面](../../validation/figures/acoustic_piston_line.svg)

<div class="tiny box">

粗网格误差大是因为一个波长内节点不足，不能把边界公式本身误判为失效；加密后约二阶收敛。

</div>

---

## 18. 单极子柱面辐射与多普勒：2组计算

同一简谐高斯单极子置于 $[-4,4]^2$ 混合网格，外边界吸收，分别改变背景流。

<div class="columns">
<div class="card">

### `radiation_stationary`
- $M=0$；二维柱面波远场近似 $p_{\mathrm{rms}}\propto r^{-1/2}$；
- 计算 $r=1$ 与 $r=2$ 的幅值比：$1.417160$；
- 理论 $\sqrt2=1.414214$；差 **0.208%**；
- $x/y$ 方向各向同性误差 **1.120%**。

</div>
<div class="card">

### `radiation_convected`
- $M_x=0.3$；上游波长 $0.7$、下游 $1.3$；
- 实测 $\lambda_{\mathrm{dn}}/\lambda_{\mathrm{up}}=1.840637$；
- 理论 $1.3/0.7=1.857143$；
- 差异 **0.889%**。

</div>
</div>

![h:310 柱面扩展和多普勒波长比](../../validation/figures/acoustic_radiation_doppler.svg)

---

## 19. 圆柱卡门涡街风鸣音：1个完整工作流

<div class="cols3 tiny">
<div>

![h:245 圆柱涡街](../../validation/figures/cylinder_aeolian_vorticity.svg)

**① 近场流场**
`cylinder_aeolian/flow.in`：$Re=150$、2304单元、BDF2、$dt=0.02$。测得 $St=0.162779$，参考 $0.183$；$\overline C_d=1.374219$，参考约 $1.32$。

</div>
<div>

![h:245 圆柱风鸣音声压](../../validation/figures/cylinder_aeolian_pressure.svg)

**② 力历史变成声源**
取末三周期升阻力，去均值并写为 Curle 偶极子。$c_0=5,\mathbf U=(1,0)$，故 $M=0.2$；声场7200个混合单元。

</div>
<div>

![h:245 圆柱风鸣音指向性](../../validation/figures/cylinder_aeolian_directivity.svg)

**③ 远场检查**
$r=10D$ 横向/轴向基频幅值比 **36.939**，显示主升力偶极子的“8”字形指向性；同时保留对流多普勒效应。

</div>
</div>

<div class="box small">

这是单向混合流声计算：不可压近场压力不会直接当作远场声压，声场由**脉动力历史**驱动。

</div>

---

## 20. 流声耦合：均匀流与剪切流，2组计算

<div class="columns tiny">
<div class="card">

### `uniform_convected_wave`
- 流场：$40\times8$ 四边形网格，$\mathbf U=(0.3,0)$；
- 声场：$80\times16$ 网格（$x<1$ 四边形、$x>1$ 三角形）；
- 传递：$(\rho_0,c_0,\mathbf U)$ 在内存中映射；
- 比较：一个对流周期后与 $\sin[2\pi x-2\pi(1.3)t]$ 比较；
- 结果：中心线 $L_2=\mathbf{1.043906\%}$，波前穿过拓扑过渡面保持平直。

</div>
<div class="card">

### `poiseuille_shear_refraction`
- 流场：$40\times16$，$U_{\mathrm{mean}}=0.25$、中心 $0.375$；
- 声场：$80\times20$，初始高斯脉冲位于 $(1,0.5)$；
- 传递：抛物线 $M_x(y)$；计算到 $t=1.5$；
- 波峰：中心 $2.70$、壁面 $2.80$，平均 $2.75$ m（静止 $2.50$，均匀流估计 $2.875$；半定量）；
- 壁面/中心峰值比 $\mathbf{1.874}$（剪切折射，无参考解，定性）。

</div>
</div>

![h:315 均匀流映射与剪切流折射](../../validation/figures/coupling_flow_acoustic_shear_contour.svg)

---

## 21. 流声耦合：温度折射与斜流吸收，2组计算

<div class="c55">
<div class="tiny">

### `complex_aeroacoustic_thermal_refraction`
- 分层温度场传给 $64\times20$ 声学网格：底壁 $600$ K、顶壁 $300$ K，$c(T)=\sqrt{\gamma RT}$；
- 热侧声速约 $1.414$，冷侧 $1.0$；计算至 $t=1.8$；
- 声能向低声速冷壁偏折：冷壁/热壁最大声压 **2.48**（无参考解，定性）；
- 两壁最大声压位置 $x=2.62$ / $3.94$ m 未必属于同一波峰，不能当作波前位置与声速比比较。

### `complex_acoustic_oblique_absorbing`
- 纯声学算例，背景流直接给定：$[0,4]^2$，$\mathbf M=(0.2,0.15)$，四壁均为含流吸收边界；
- 中心简谐单极子 $f=1$ Hz，计算至 $t=3.5$；
- $\lambda_{\mathrm{up}}=0.736$（理论0.75），$\lambda_{\mathrm{dn}}=1.239$（理论1.25）；
- 波长比 **1.685** vs **1.667**，差 **1.104%**。

</div>
<div>

![h:540 热分层声折射与斜向平均流吸收边界](../figures/chap8/res8-thermal-refraction-absorbing.svg)

</div>
</div>

---

## 22. 固声耦合：一维弹性柱—封闭声腔，1组计算

<div class="c55">
<div class="small">

`coupled_bar_cavity_vibroacoustics`：左端固支弹性柱与右端刚壁声腔在 $x=1$ 双向耦合。柱 $c_s=3,Z_s=30$；声腔 $c_a=2,Z_a=2$。

精确频散方程：

$$
30\cot(\omega/3)+2\cot(\omega/2)=0.
$$

| 指标 | 数值 | 参考 |
|---|---:|---:|
| 耦合基频 $\omega_{\mathrm{num}}$ | 4.571274 rad/s | 精确根 4.543742 |
| 频率差 | **0.6059%** | 真空基频 4.7124 |
| 最大声能/初始结构能 | 42.8% | 周期交换 |
| $E_s+W_{a\leftarrow s}$ 漂移 | $7.22\times10^{-5}$ | 只用界面功记账 |
| $E_s+E_a$ 漂移 | $1.27\times10^{-2}$ | 含声学侧离散误差 |

时间推进：Newmark–Newmark，$dt=0.005$ s、800步，平均约3次 Aitken 子迭代/步。

</div>
<div>

![h:280 柱腔频散精确根](../figures/chap8/res8-vibro-dispersion.svg)

![h:235 柱腔能量交换](../figures/chap8/res8-vibro-energy.svg)

</div>
</div>

---

## 23. 固声耦合：二维非匹配板—腔，1组计算

<div class="c55">
<div>

`complex_vibro_2d_plate_cavity` 把两端固支薄板（$20\times2$）与二维声腔（$25\times25$）在非匹配底界面上双向耦合。

- 初始声腔 `(0,1)` 模态接近薄板一阶弯曲频率，形成强共振拍频；
- 最大 **89.2%** 初始声能周期性转成结构机械能；
- 每步保存/回滚两侧状态，平均 **5.0次** Aitken 子迭代；
- 真实物理总能量 $E_s+E_a$ 相对漂移仅 **$6.9903\times10^{-5}$（0.00699%）**；
- 验证总力守恒的重叠段映射与隐式时间层一致性（两套网格非嵌套，虚功只近似守恒）。

</div>
<div>

![h:405 二维板腔能量交换与声压](../../validation/figures/coupling_complex_vibro_plate.svg)

</div>
</div>

---

## 24. 40组覆盖核对：按物理问题回忆

| 物理问题 | 已介绍算例 | 数量 |
|---|---|---:|
| 腔体、静止/对流/斜向行波、吸收与硬壁 | `cavity_*` 6 + `plane_*` 3 + `convected_*` 3 + `oblique_*` 3 + `absorbing` + `rigid` | 17 |
| FVM/FEM 同网格对比 | 腔体4 + 静止/对流/吸收/斜波各1 | 8 |
| 阻抗、双介质、活塞、辐射 | 阻抗2 + 双介质1 + 活塞3 + 辐射2 | 8 |
| 圆柱风鸣音 | `cylinder_aeolian` 工作流 | 1 |
| 流声映射与折射 | 均匀流1 + 剪切流1 + 热折射1 + 斜流吸收1 | 4 |
| 双向固声耦合 | 一维柱—腔1 + 二维板—腔1 | 2 |
| **总计** | **33 + 1 + 6** | **40** |

<div class="box">

学习建议：先复现 `cavity_fine`、`plane_fine` 和 `absorbing`，再做 `uniform_convected_wave`；理解单向映射后，最后运行两个双向固声算例。

</div>

---

## 25. 复现、阅读顺序与结果位置

```bash
make -j

# 33组独立声学计算/对比
make validate-acoustic

# 圆柱涡街 → Curle偶极子 → 远场声学
make cylinder-aeolian

# 均匀流/剪切流 + 一维柱—腔
make validate-coupling

# 热折射/斜流吸收 + 二维板—腔
make validate-coupling-complex
```

<div class="columns small">
<div class="card">

### 教材与报告
- `textbook/Chap5-acoustic.md`：完整离散推导；
- `textbook/Chap8-acoustic-flow-structure.md`：耦合方程、界面与算法；
- `validation/acoustic_validation.md`；
- `validation/coupling_validation.md` 与 `coupling_complex_validation.md`。

</div>
<div class="card">

### 结果先读哪些文件？
1. `validation/acoustic_metrics.csv` 与其他 `acoustic_*metrics.csv`；
2. `validation/coupling_metrics.csv`、`coupling_complex_metrics.csv`；
3. 各算例 `results/*_summary.csv` 与 `coupling_history.csv`；
4. 最后再看 Tecplot 云图和 SVG 对比图。

</div>
</div>
