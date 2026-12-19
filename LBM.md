# 格子玻尔兹曼算法说明

本文档说明本项目中单相和两相格子玻尔兹曼方法的基本原理、代码实现方式和当前案例设置。

## 文件驱动的初始化与求解

通用入口为 `lbm_blockMesh`、`lbm_setFields`、`lbm_solver`。案例文件格式、配置参数和操作顺序见 README 的“从案例文件驱动通用 LBM 求解器”。
`src/foam_case.cpp` 按词法 token 解析 ASCII 文件，保留字典与列表层次，不执行代码或预处理指令。
导入器从 faces/owner/neighbour 恢复每个单元的八个顶点及六个面，检查轴对齐、统一边长、面朝向、相邻单元中心间距和 boundary 连续覆盖。
根据几何中心建立 OpenFOAM cell label 到 LBM scalar index 的映射，非均匀字段按该映射赋值，不能依赖文件恰好采用 x 优先编号。

二维保留单层 z 方向空边界，三维使用 D3Q19/D3Q27。物理固壁外填充一层固体格点，包围盒中缺失体素也视为固体；固壁位于流体格点与固体格点之间的半格处。
可选 `0/solid` 在输入网格的单元中心用 0/1 标记流体/固体；`setFields` 可以通过球形或盒形区域赋值，导出时固体从流体网格剔除。默认仍为半格反弹；单相可选解析距离或三角面交点做 BFL 曲面插值，见第 12、16 节。导出网格仍保留体素阶梯面。
OpenFOAM 几何坐标通过快照的 origin/spacing 保留。标准 LBM 的活动方向间距必须相等；未提供 `constant/lbmProperties` 时，仅改变几何尺度不会自动完成物理标定。

四类求解器保留既有构造与 step 接口。`initialize_fields` 根据用户给定的密度和物理速度建立平衡分布，有力时再扣除半步源项；两相分别处理两个组分，见第 4 节。
封闭域与导入几何均复用掩膜迁移。开放边界限制在左入口/右出口；两相默认指定入口速度和组分密度、出口复制上游两组分分布。单相与颜色梯度两相还可选速度入口/密度出口。
初始 0/ 值按用户文件保留，边界条件从第一个时间步持续施加。这里不读取非平衡分布函数，不能当作数值状态完全一致的重启。

新增 `lbm_case_input` 测试覆盖二维/三维单相及两相四条路径、反转 cell 编号、uniform/nonuniform 初值、球形相区、盒形多孔区、p 到 rho 转换、输入不被求解器改写，以及非法网格/字段/边界拒绝。

## OpenFOAM 场导出

四类求解器的 `openfoam_snapshot()` 复制当前宏观场；共用 `OpenFoamWriter` 将其写为 ASCII OpenFOAM 数据。
不会修改分布函数或执行额外碰撞。二维网格在 z 方向挤出一层，三维输出全部流体体素。
每个流体格点对应一个六面体，边长取输入网格的 `spacing`，面位于格点中心两侧半格处。
固体不作为流体单元导出，内部障碍的暴露面组成 `walls`；多孔区域仍是流体单元，用 `porosity` 表示。
内部面排在边界面之前，owner 编号小于 neighbour，顶点顺序保证法向由 owner 指向 neighbour。
共用顶点去重，边界按 patch 连续存储。二维前后面为 `empty`，其余场边界用邻接单元值作 `calculated` 后处理值。

未启用 SI 时，场采用无量纲格子单位，时间目录为整数步数；SI 单相模式按第 12 节转换物理单位和时间。
`U` 是求解器宏观混合速度，`rho` 为总密度，格子模式 `p = cs2 * rho = rho/3` 为理想部分压强。
`speed=|U|` 用于直接着色，`vorticity=∇×U`、`divergence=∇·U` 用相邻流体格点相对输入几何坐标的中心差分计算；紧邻固体或外边界时采用单边差分，缺少两侧相邻流体格点时该方向导数取 0。SI 模式单位为 1/s；格子模式仍相对输入坐标求导。障碍边缘的涡量仅用于定性观察，不替代壁面剪切应力计算。
Shan-Chen 两相另存 `pBulk = cs2 * (rho + G * psi(rhoA) * psi(rhoB))`，其中 `psi(rho)=1-exp(-rho)`。颜色梯度模型不叠加伪势，`pBulk = p = rho/3`。
该式来自对称双组分相互作用的均匀体相状态关系；它不包含界面梯度压力张量、壁面润湿应力或 Darcy 阻力造成的附加项，不能当作完整界面法向应力。

`alpha.A = rhoA/(rhoA+rhoB)`，`alpha.B = 1-alpha.A`，`phase = alpha.A-alpha.B`。
这里的 alpha 是密度分数，可用于当前近等密度案例的饱和度可视化；未定义各相本征密度时，不宣称它是严格的体积饱和度。
多孔介质占整个体素的 A 相体积分数代理为 `porosity * alpha.A`，而孔隙内饱和度代理为 `alpha.A`。
输出不把 `rho_low` 微量组分截断，保留原始计算值。

文件是后处理交换格式，不是将 LBM 转换为 OpenFOAM 有限体积求解器：周期耦合、移动壁面、接触角和驱动力仍由原 LBM 算法负责。
仅提供用于识别案例的 `system/controlDict`，没有续算用的 `fvSchemes`、`fvSolution` 和材料模型。
时间序列在每个 `output_interval` 写盘，固定保存到 `result/openfoam/<案例名>`。重跑时按 `.lbm-times` 清单清理已知场和旧时间目录，再覆盖网格，避免积累旧帧；全场 ASCII 数据比 SVG 切片占用更多磁盘。
`0/` 保存真实初始场。ParaView 的 `Skip Zero Time` 会隐藏该目录，需取消勾选后刷新读取器时间列表，必要时重新打开案例。
`lbm_openfoam_tests` 检查网格闭合、正体积、面和 patch 索引、二维 empty 面、四类求解器场映射、饱和度和与非法拓扑修改。

## 1. D2Q9 格子模型

项目采用二维九速度 D2Q9 模型。每个格点存储 9 个分布函数 `f_i`，方向包括 1 个静止方向、4 个轴向方向和 4 个对角方向。方向、权重和反向方向定义在 `include/lbm/lattice.hpp` 中。

宏观密度和速度由分布函数求矩得到：

```text
rho = sum_i f_i
rho * u = sum_i c_i * f_i
```

其中 `c_i` 是第 `i` 个离散速度。D2Q9 的格子声速平方为 `cs2 = 1/3`。

本次升级只改变碰撞与力项离散，不增加速度方向。模型仍是二维、等温、低马赫数方法；MRT 能改善稳定性和非流体模态误差，但不能把 D2Q9 变成高马赫数可压缩模型，也不能消除二值几何掩膜的阶梯边界误差。

## 2. MRT 与 BGK 碰撞模型

项目默认使用多松弛时间 MRT 碰撞，同时保留原单松弛时间 BGK 模型。两种模型共用 D2Q9 速度、权重、平衡分布和 9 个分布函数的内存布局。

BGK 模型为：

```text
f_i(x + c_i, t + 1) = f_i(x, t) - omega * (f_i - f_i_eq)
omega = 1 / tau
nu = cs2 * (tau - 0.5)
```

`tau` 控制运动黏度，必须大于 `0.5`，否则黏度非正，计算会失去物理意义。

MRT 先用固定矩阵 `M` 把分布函数转换到矩空间：

```text
m = M f
m* = m - S (m - m_eq)
f* = M^-1 m*
```

矩向量包含密度、能量、两个动量、两个能量通量和两个剪切应力矩。质量和单相动量模态不松弛；剪切应力模态仍使用 `1/tau`，因此运动黏度公式保持不变。能量、体积和能量通量模态使用 `MrtRelaxationRates` 中相互独立的松弛率，用于抑制不参与宏观流动的数值模态。

`SolverConfig::collision_model` 和 `TwoPhaseConfig::collision_model` 默认为 `CollisionModel::MRT`。设为 `CollisionModel::BGK` 可切回旧公式。MRT 的非守恒松弛率必须位于 `(0, 2)`。

每一步计算分为三段：

1. `compute_macroscopic()`：由分布函数求密度和速度。
2. `collide()`：按配置使用 MRT 或 BGK 把分布函数松弛到平衡态。
3. `stream_periodic()` 或 `stream_lid_driven_cavity()`：把碰撞后的分布函数沿格子方向迁移。

平衡分布 `f_i_eq` 使用低马赫数二阶展开：

```text
f_i_eq = w_i * rho * (1 + 3 c_i.u + 4.5 (c_i.u)^2 - 1.5 u.u)
```

该形式适合不可压或弱可压低速流动。实际使用时应保持速度远小于格子声速。

## 3. 单相案例

周期剪切波案例使用周期边界。初始速度场为正弦剪切波，随着黏性耗散逐渐衰减，可用于观察质量守恒和黏性扩散。

顶盖驱动方腔案例把四周设为固体壁面，顶壁以给定速度运动。固壁在迁移阶段使用反弹边界，顶盖额外加入运动壁面动量修正，从而形成经典方腔主涡结构。

两个单相案例仅输出完整 OpenFOAM 场时间序列：

```text
result/openfoam/periodic_shear/lbm.foam
result/openfoam/lid_driven_cavity/lbm.foam
```

## 4. 两相模型

两相求解器位于 `include/lbm/two_phase_solver.hpp` 和 `src/two_phase_solver.cpp`。当前实现使用两个分布函数集合：

```text
fa_i：红色注入相 A
fb_i：蓝色被驱替相 B
```

两个组分分别计算密度：

```text
rho_a = sum_i fa_i
rho_b = sum_i fb_i
rho = rho_a + rho_b
```

混合速度由总动量和半步力修正得到：

```text
u = (sum_i c_i * (fa_i + fb_i) + 0.5 * F_total) / rho
```

默认模型 `twoPhaseModel shanChen` 的两相分离通过 Shan-Chen 伪势力实现。伪势函数为：

```text
psi(rho) = 1 - exp(-rho)
```

A 相受到邻近 B 相的伪势作用，B 相受到邻近 A 相的伪势作用。正的 `interaction_strength` 会促使两种组分分离并形成有限厚度界面。

带力碰撞使用 Guo 力项。BGK 模式用标量因子 `(1 - omega/2)` 修正；MRT 模式先把力源转换到矩空间，再按 `(I - S/2) M F` 修正每个模态，避免用同一个松弛频率处理所有物理矩。

两组分的 Shan-Chen 内力按无序格点链路成对计算。每次计算 A 格点受到的力时，同时给对应 B 格点施加等大反向力；反向组分组合也在同一链路内处理。因此计算域内部的流体相互作用全域合力在浮点误差范围内为零。开放入口和出口外侧使用零法向梯度的虚拟储液层补齐伪势邻居，避免边界格点因缺少半侧邻居产生各向异性加速；该部分属于外部储液层施加的边界作用，不计入内部力平衡。

### 4.1 Shan-Chen 动量和时间层

D2Q9、D3Q19 和 D3Q27 共用 `src/two_phase_common.hpp`。记 `j_k = sum_i c_i f_ki`、`omega_k = 1/tau_k`。当松弛时间不同时，直接把物理速度 `u` 用作两组分的碰撞平衡速度会产生额外净动量。改用：

```text
v = sum_k omega_k (j_k + F_k/2) / sum_k omega_k rho_k
delta j_k = -omega_k (j_k - rho_k v) + (1 - omega_k/2) F_k
sum_k delta j_k = F_A + F_B
```

仅平衡分布使用 `v`，Guo 源项与输出仍使用物理速度 `u`。当两相松弛时间相同，`v = u`。以上等式针对局部碰撞；反弹壁面、外力和开放边界都可能改变全域动量。

初始场和每步重建的速度入口用 `f_eq(rho_k,u) - Guo_k(u,F_k)/2`，保证原始总动量为 `rho*u - F_total/2`。每步用当前缓存的速度和力碰撞，经可选界面重着色、迁移、边界更新后，先计算所有新密度，再重算同一时刻的力和物理速度。初始条件不会复用上次求解的力。

### 4.2 界面与诊断

允许任一组分为零，但流体总密度必须有限且为正。尖锐界面过松弛可能出现负组分分布。若每个方向的总分布非负，先将 A 限制在该方向可用范围，再按剩余容量分摊质量残差，B 由差值得到。这样保持组分质量、逐方向总分布及混合动量，但会改变局部组分通量。若总分布本身为负则不强制截断；出现负组分密度时报告格点并停止。

Shan-Chen 的 `recoloring` 在 [0,1] 内，0 关闭锐化。在 `0.04 <= alpha.A <= 0.96` 且相梯度非零的区域，根据离散速度和相梯度夹角重分配两相，再做相同的守恒修正。固体侧缺失的梯度贡献按零差值处理。锐化用于控制数值扩散，不能替代表面张力、接触角和网格收敛标定。未启用或强度过低时，小液滴仍可能逐渐溶解。

`diagnostics().phase` 提供流体格点的总物理动量、最大 A 相分数、核心格数、混合格数、跨界格链数、负分布数和最近一次碰撞的限制格数。核心区定义为 `alpha.A > 0.5`，混合区定义为 `0.1 < alpha.A < 0.9`。等效界面厚度为混合格数除以跨越核心边界的轴向流体格链数，单位为格，受网格方向影响；无跨界格链时返回 0。该量不是法向厚度，需结合核心大小和相场切片判断。

### 4.3 颜色梯度模型

`twoPhaseModel colorGradient;` 切换到独立的混合物碰撞、表面应力扰动、组分重着色路径。D2Q9、D3Q19、D3Q27 共用 `src/color_gradient.hpp` 和 `src/color_gradient.cpp`。不再调用伪势、壁面黏附或原液滴案例的短程排斥力，也不叠加第 4.2 节的二次锐化。外力、Darcy/Forchheimer 阻力、迁移和半格反弹仍共用。

1. 对同一时间层的组分场计算颜色梯度。令 `alpha = rhoA/rho`、`phi = 2 alpha - 1`，对可用流体格链计算 `g = sum_i w_i c_i (phi(x+c_i)-phi(x))/cs2`。开口外沿法向延拓相场。界面法向 `n = g/|g|` 从 B 指向 A，无可分辨梯度时不施加扰动或锐化。
2. 以 `f = fA + fB` 做一次 BGK 或 MRT 碰撞，采用 `tau = alpha tauA + (1-alpha) tauB`、混合物物理速度和总 Guo 源项。颜色梯度模型没有单独松弛两组分动量的步骤。
3. 在二阶 Hermite 基上加入下式的应力扰动。界面两端的 phi 相差 2，因此离散界面权重取 `|g|/2`。零阶、一阶矩均不变，偏应力和体积部分分别用剪切、体积松弛率注入。

```text
T = sigma |g| (n n - I) / 2
Tiso = tr(T) I / d,   Tdev = T - Tiso
delta f_i = w_i (c_i c_i - cs2 I) : (Tdev/tau + s_bulk Tiso) / (2 cs2^2)
```

这里 d 是空间维数，冒号为张量双点积。BGK 下 `s_bulk=1/tau`，MRT 使用 `mrt.bulk`。表面应力改变动量通量，不是附加净体力。测压时取界面外侧和液滴中心的体相压强，不直接用过渡层的标量 p 代替法向应力。

4. 对扰动后的总分布 `f*` 逐方向拆分，静止方向的余弦取零：

```text
fA_i = alpha f*_i + beta rho alpha (1-alpha) w_i cos(c_i,n)
fB_i = f*_i - fA_i
```

严格纯相原样保留，混合区使用第 4.2 节的容量修正，没有额外的相分数截断带。若总分布本身为负或不有限则报错，不能通过限制组分修复。关闭锐化仍要拆分混合物，界面可能扩散。

**润湿边界**：由固体格链加权求指向固体的单位法向 m，把 g 在壁面上的投影归一化为 t，目标方向为 `n = cos(theta) m + sin(theta) t`，角度从 A 相内侧量。用可用格链的切向二阶矩修正缺失导数，再除以 sin(theta) 恢复模长，上限为原梯度模长的两倍。切向不可辨时保留原梯度，不任意挑选方向。阶梯曲面、角点和极端角度的误差可能更大；不含动态接触角和滞后模型。

**开放边界**：`openBoundary velocityPressure;` 在迁移后重构混合分布，保留半步力修正。左侧指定均匀速度和 A 分数，右侧指定密度、切向速度沿用内侧值，A 分数取迁移后内侧相邻单元的值。重构后按相分数拆分。开口格点必须处于自由流区。该边界不是无反射条件，开放域的组分质量可随进出流改变。

**配置**：文件中 `surfaceTension` 为非负格子表面张力（默认 0.01），`recoloring` 为 [0,1] 的 beta（默认 0.7），`contactAngle` 要求在 (0,180) 度内。C++ 配置保持原有默认值，可按如下方式显式启用：

```cpp
lbm::TwoPhaseConfig c; // 三维换为 TwoPhaseConfig3D
c.phase_model = lbm::TwoPhaseModel::ColorGradient;
c.tau_a = c.tau_b = 0.85;
c.rho_low = 0;
c.body_force_x = c.body_force_y = 0;
c.surface_tension = 0.025;
c.recoloring_strength = 0.7;
c.contact_angle_degrees = 60;
```

此实现按近等密度、等温、低马赫数设计，未标定高密度比、真实物性或动态润湿。实测 Laplace 压差与平壁接触角见 [ACCURACY.md](ACCURACY.md) 第 10 节。方法背景：[颜色梯度扰动和重着色](https://journals.aps.org/pre/abstract/10.1103/PhysRevE.98.013305)、[几何润湿边界](https://www.sciencedirect.com/science/article/pii/S030917081731028X)。本项目的二阶矩投影和缺失格链修正以上述实现为准。

## 5. 细管驱替和接触角

细管两相驱替案例位于 `examples/capillary_displacement.cpp`。当前设置为：

- 上下边界是固体细管壁面。
- 初始时管内流体全部为蓝色 B 相。
- 左边界持续注入红色 A 相。
- 右边界按方向复制上游相邻格点的 A/B 分布，近似零梯度，不再截断出口速度或给组分补底密度。
- 计算按设置的总步数执行，不再按出口红相占比提前结束。

接触角通过流体-固体黏附力近似体现。代码把 `contact_angle_degrees` 转换为 `cos(theta)`，再让固壁对 A/B 两相施加相反偏好：

```text
theta < 90 deg：A 相更润湿壁面
theta = 90 deg：中性润湿
theta > 90 deg：B 相更润湿壁面
```

这不是严格的几何接触角边界条件，而是 Shan-Chen 模型中常用的壁面润湿力近似。实际接触角还会受到网格分辨率、相互作用强度、密度比和壁面黏附强度共同影响。

## 6. 多孔介质和多尺度流动近似

当前细管案例在管道中间加入一段多孔介质。自由流动区域孔隙度为 `1.0`，多孔介质区域孔隙度为 `0.3`。多孔区不是固体墙，也不是把孔道逐个解析出来，而是在格点尺度上引入一个体积平均的阻力项，用来近似更小孔隙尺度对宏观流动的影响。

代码中的孔隙度场 `porosity_` 具有两层含义：

```text
epsilon = 1.0：自由流动区域
epsilon = 0.3：多孔介质代表体积单元
epsilon = 0.0：固体壁面
```

多孔介质等效渗透率采用 Kozeny-Carman 型关系：

```text
K = d_p^2 * epsilon^3 / (180 * (1 - epsilon)^2)
```

其中 `d_p` 是配置中的等效孔径，单位为格点长度。阻力项包含 Darcy 线性阻力和 Forchheimer 非线性惯性阻力：

```text
F_drag = -rho * (a_D * u_pore + a_F * |u_pore| * u_pore)
u_pore = u / epsilon
```

这里 `u` 是 LBM 求得的表观速度，`u_pore` 是孔隙内平均速度。阻力再按 A/B 两相密度占比分配到两个组分的 Guo 力项中。这样自由流区仍主要表现为两相 LBM，进入多孔区后则表现出 Darcy/Forchheimer 型宏观阻滞，是一种单网格上的多尺度近似。

设 `w` 为原始动量加上除阻力以外的半步力后除以总密度所得速度。将阻力代回半步力公式，取正根，直接得到同一时间层的表观速度：

```text
h = 1 + a_D / (2 epsilon)
u = 2 w / (h + sqrt(h^2 + 2 a_F |w| / epsilon^2))
```

初始场和速度入口的速度已知，直接据此计算阻力，不再求根。

## 7. 液滴撞击固体表面案例

液滴撞击案例位于 `examples/droplet_impact.cpp`，复用两相 Shan-Chen 求解器，但使用封闭固壁时间步 `step_closed()`。该时间步不施加入口/出口边界，分布函数撞到计算域边界和固体表面时执行反弹。

案例初始化方式如下：

- 红色 A 相被初始化为一个带有限厚度界面的圆形液滴。
- 蓝色 B 相填充液滴外部环境。
- 底部为固体撞击表面，侧边和顶部作为封闭反弹边界。
- 液滴初始给定向下速度；体力项可用于补充重力，本案例主要由初始下落速度驱动。
- 固体表面设置为较大接触角，使液滴在撞击后更容易收缩并出现回弹。

该案例输出：

```text
result/openfoam/droplet_impact/lbm.foam
```

控制台给出质心最低值和其后的最大升高量。二维示例还检查近壁三层内是否出现 `phase > -0.35`。在 ParaView 中用固定 [0,1] 色标查看 `alpha.A`，三维可在液滴中心做切片。仅质心升高不能证明液滴整体离壁；应同时检查连通性、铺展、回缩和近壁间隙。示例含经验短程排斥力，并非已标定的动态接触角模型。

## 8. 两相可视化

OpenFOAM 的 `phase` 字段保存相场：

```text
phi = (rho_a - rho_b) / rho
```

含义如下：

```text
phi ->  1：红色注入相占优
phi -> -1：蓝色被驱替相占优
phi ->  0：两相界面
```

界面的显示颜色由 ParaView 色带决定。例如选择蓝-黄-红色带，可将 `phi = 0` 的界面显示为黄色。程序不再生成带预设色带的 SVG。

两相案例最终输出：

```text
result/openfoam/capillary_displacement/lbm.foam
result/openfoam/droplet_impact/lbm.foam
result/openfoam/geometry_displacement/lbm.foam
```

细管中间的多孔介质区域用 `porosity` 字段标记，在 ParaView 中可单独着色显示。

## 9. 几何掩膜导入与边界条件

通用几何读取器位于 `include/lbm/geometry_mask.hpp` 和 `src/geometry_mask.cpp`。它把 `.geom` 文本文件转换为与求解器网格一一对应的单元类型。文件第一行是物理上边界，而求解器内部 `y = 0` 位于底部，因此读取时会反转行坐标。

字符定义如下：

```text
.：自由流体单元
#：固体或障碍物单元
I：左边界入口单元
O：右边界出口单元
P：体积平均多孔流体单元
```

读取器会检查非空行等宽、字符合法性、入口/出口所在列以及是否存在流体单元。求解器初始化时还会检查至少存在一个入口和一个出口，并确认每个入口、出口与域内流体相连。错误信息包含行列位置，便于直接修改几何文件。

单相几何流使用 `initialize_masked_flow()` 和 `step_masked_flow()`。`#` 在迁移阶段执行半格反弹，`I` 每步重构为给定密度和速度的平衡分布，`O` 复制内侧相邻单元的分布函数，近似实现一阶零梯度出口。`P` 在单相求解器中与 `.` 相同。

两相几何驱替使用 `initialize_geometry_displacement()` 和普通 `step()`。入口持续注入红色 A 相，其他流体与出口初始填充蓝色 B 相；`P` 把 `porous_porosity` 写入孔隙度场，并复用第 6 节的 Darcy/Forchheimer 阻力。该模式的入口/出口只作用于文件中标记的格点，不改变细管驱替和液滴碰撞案例的默认边界。

默认几何 `geometry/channel_obstacle.geom` 同时包含菱形固体障碍和孔隙度 `0.3` 的多孔区域。对应输出为：

```text
result/openfoam/geometry_flow/lbm.foam
result/openfoam/geometry_displacement/lbm.foam
```

纯 `.geom` 导入仍是格点级阶梯近似。通用单相文件入口可额外提供解析曲面距离做插值反弹；三维外部表面见第 16 节，不支持任意非结构格子。

## 10. 输出和构建约定

项目仅按输出间隔保存 OpenFOAM 网格与场数据到源码根目录下的 `result` 文件夹。可执行程序及 DLL/PDB 放到根目录 `bin`，LIB/EXP 放到同级 `lib`，均不加构建版本子目录：

```text
bin/                      exe, dll, pdb
lib/   lib, exp
```

默认构建类型是 `RelWithDebInfo`，推荐使用：

```powershell
.\scripts\build_vs2022.bat
```

## 11. 三维 D3Q19 与 D3Q27 扩展

三维模块与原有 D2Q9 模块并行存在，不改变 `D2Q9`、`Grid`、`Solver` 和
`TwoPhaseSolver` 的公开调用。新增接口为：

```text
Lattice3DModel::D3Q19 / D3Q27
Grid3D
Solver3D
TwoPhaseSolver3D
GeometryMask3D
```

D3Q19 包含静止方向、6 个面中心方向和 12 个棱方向，共 19 个分布函数，
默认用于三维单相流。D3Q27 再增加 8 个立方体角点方向，共 27 个分布函数，
对三维界面梯度和壁面方向具有更完整的立方对称性，因此两相求解器默认使用
D3Q27。两种格子的声速平方仍为 `1/3`，平衡分布仍使用低马赫数二阶展开。

三维 MRT 采用 Hermite 矩子空间分解。非平衡分布被分解为：

```text
密度模态
三个动量模态
体积应力模态
五个独立剪切应力模态
剩余高阶动理学模态
```

单相密度和动量保持守恒；剪切应力以 `1/tau` 松弛，体积应力和高阶模态分别
使用 `MrtRelaxationRates3D::bulk` 与 `kinetic`。Shan-Chen 的 A/B 组分的动量以各自
`1/tau_a`、`1/tau_b` 向第 4 节的加权平衡速度 `v` 松弛。Guo 力项使用相同的矩分解，并对
每个子空间应用对应的 `(1 - s/2)` 修正。BGK 分支保留统一松弛公式。

三维两相求解器可选第 4.3 节的颜色梯度模型，默认使用 Shan-Chen 多组分伪势。后者每条三维无序格点链路只计算
一次，并把作用力等大反向累加到两个端点。润湿力不再假定壁面位于底部，而是
根据当前流体格点周围的三维固体指示函数求局部壁面方向，因此体素障碍的侧面、
棱和曲面阶梯都能参与接触角作用。多孔单元继续使用 Kozeny-Carman 渗透率与
三维 Darcy/Forchheimer 阻力。

三维体素文件由 `GeometryMask3D` 读取，格式为：

```text
LBM_GEOMETRY_3D nx ny nz
SLICE 0
<ny 行等宽字符>
SLICE 1
<ny 行等宽字符>
...
```

字符仍为 `.`、`#`、`I`、`O`、`P`。切片按求解器 `z` 坐标递增排列，每个
切片的首行对应物理上边界。当前只支持 `x` 最小端入口和 `x` 最大端出口。
纯 `.geom3d` 曲面仍是体素阶梯近似。`initialize_fields` 的单相路径可携带解析距离并启用 BFL；两相不使用该插值边界。

三维示例仅保存完整三维 OpenFOAM 网格与场，使用 ParaView 查看时间序列：

```text
result/openfoam/d3_lid_driven_cavity/lbm.foam
result/openfoam/d3_geometry_flow/lbm.foam
result/openfoam/d3_geometry_displacement/lbm.foam
result/openfoam/d3_droplet_impact/lbm.foam
```

三维液滴示例用于验证球形界面、撞壁和铺展。当前小网格参数不把整体离壁回弹
作为默认验收条件；若研究三维回弹，需要进行网格收敛、表面张力标定和动态接触
角参数扫描，不能只提高人工壁面排斥力。

三维存储量显著增加。仅双缓冲分布函数，D3Q19 单相约为每格 `304 B`；
D3Q27 两相的四组分布函数约为每格 `864 B`，尚未计入密度、速度、力和固体场。
因此默认案例使用较小体素域。该扩展仍是等温、低马赫数、弱可压缩模型，不能
用于高马赫数可压缩流或直接替代三维热流模型。

## 12. 单相物理尺度与精度路径

### SI 与格子变量

`include/lbm/units.hpp` 集中保存长度步长 dx、时间步长 dt、参考密度 rho0 和参考压强 p0。
仅存在 `constant/lbmProperties` 的单相文件案例启用 SI；不改变原有库构造或时间步签名。
内部始终在 dxLB=dtLB=rho0LB=1 的均匀格子上计算：

```text
uSI = uLB * dx/dt
rhoSI = rho0 * rhoLB
nuLB = nuSI * dt/dx²
tau = 0.5 + 3*nuLB
pSI = p0 + rho0*(dx/dt)²*(rhoLB - 1)/3
forceDensityLB = forceDensitySI * dt²/(rho0*dx)
accelerationLB = accelerationSI * dt²/dx
```

压强输入按上式反解密度，不能指定任意独立的 p 和 rho；同时提供二者时检查其内部与固定边界的一致性。
SI 模式禁止显式 `tau`，避免与物理黏度矛盾。输出 `U/rho/p` 分别为 m/s、kg/m³、Pa，时间目录为秒。
旧格子案例的压强仍为 rho/3，不减参考密度。二维 z 厚度独立，不参与 dx 和 tau 的推导。

`lbm_refineCase` 以原始均匀初场为模板执行扩散尺度细化：dx/r、dt/r²，因此 uLB/r、nuLB 和 tau 不变，Re 与物理时长不变。
初场几何区域在重新 blockMesh/setFields 后按细网格中心重新取样；它不是对已有非均匀场的插值重启。
目前仅支持单个均匀 hex 的 SI 单相模板；不做局部 AMR 或并行划分。

### 单相 Guo 力项

二维与三维单相碰撞共享总力密度 `F=force_density+rho*acceleration`。宏观速度为 `(sum(c*f)+F/2)/rho`。
原始源项为：

```text
Gi = wi * [3*(ci-u)·F + 9*(ci·u)*(ci·F)]
BGK: f* = f - omega*(f-feq) + (1-omega/2)*G
MRT: m* = m - S*(m-meq) + (I-S/2)*M*G
```

单相动量矩守恒，松弛率为 0，不能为了加力把它设置成剪切松弛率。
初始化使用 `f=feq-G/2`，使用户指定的初始宏观速度在半步力修正后仍精确成立。
测试覆盖 BGK/MRT 的 D2Q9、D3Q19、D3Q27 均匀加速，并用受力 Poiseuille 流检验黏度和速度剖面。
本轮未增加单相多孔阻力，也未把两相参数自动转换为 SI。

### 开放边界与 BFL 曲面

默认 `OpenBoundaryModel::Legacy` 保持旧单相调用的行为。`VelocityPressure` 默认仅重构迁移后未知的 x 向分布，保留已知分布；可选入口正则化见第 15 节。
入口指定 u 求 rho，出口指定 rho 求法向 u；使用反向非平衡关系和切向动量修正，使密度与三个动量矩一致。
加力时重构目标是原始动量 `rho*u-F/2`，体积力和加速度均参与入口密度/出口速度的代数求解。
文件入口仍仅支持 x 最小端入口、x 最大端出口；`inletProfile parabolic` 仅二维且入口值代表截面平均速度。
该压力出口不是无反射边界，也没有实现对流出口；不保证截短计算域后结果不变。

`constant/lbmGeometry` 的解析固体并集提供有符号距离 d，流体侧正、固体侧负。
流体 x 沿离散方向 ci 命中固体时，壁面链路比例 `q=d(x)/(d(x)-d(x+ci))`。
定义碰撞后分布 fout=f*i(x)、fopp=f*opp(x)、fbehind=f*i(x-ci)，壁面修正 C=6*wi*rho*ci·uw：

```text
q < 0.5: fopp(x,t+1) = 2q*fout + (1-2q)*fbehind - C
q >= 0.5: fopp(x,t+1) = [fout+(2q-1)*fopp-C]/(2q)
```

无有效解析距离或缺少流体后邻点时回退半格反弹。`interpolationFallbacks` 报告本步缺后邻点的回退数；未提供距离的掩膜壁面使用默认半格法。
两端距离的线性插值是曲面交点近似，不是解析射线求交。解析几何支持球、无限长圆柱、盒体。三维外部三角面使用直接求交，仍不支持贴体网格或曲面移动。
两相不使用 BFL，颜色梯度的开放边界见第 4.3 节；单相周期基准可通过库配置的 periodic_x/periodic_z 配合固壁运行。

### 诊断、性能与验证

通用求解器在监测步打印格子质量、密度极值、Ma、相邻监测时刻速度相对变化 dU、密度相对变化 dRho、速度散度 RMS、格子动能和入口/出口近似质量流量。
通用单相 `maxMach` 在初始与每个内部步检查，超限终止；`densityWarning` 在监测步超限只打印告警。默认仍按 endTime 计算，只有显式启用 convergence 才可能提前结束。
入口/出口通量是格子截面宏观矩近似，不包含开放边界存储变化，不能直接与单步质量变化等同。
`massBalance` 则使用每步未知分布重构引入的精确质量增量以及 BFL 引入的壁面质量修正，核对完整的离散质量收支。
`wallMass` 显式暴露 BFL 的非严格局部质量守恒，不能用很小的 massBalance 掩盖它。

壁面力按出射与反射分布的动量交换累加；标记为 obstacle 的解析/掩膜内部固体另计力系数。
`Cd_ref/Cl_ref` 使用 `0.5*rho_ref*U_ref²*A_ref` 归一化；二维 A_ref=referenceLength（单位深度），三维 A_ref=referenceLength²。
三维不是自动识别球投影面积，多个障碍也不逐个分解；不能不检查参考面积便把 Cd_ref 当作标准物体阻力系数。
computeSeconds/outputSeconds 分开计时；fluidMLUPS 只按流体单元更新计数，不代表已经做了高 Re 或湍流 DNS。

新增 `lbm_accuracy`（解析解和矩约束）、`lbm_reference`（Ghia/DFG 与三维圆管）、`lbm_precision_input`（SI、细化和输入输出一致性）测试。
详细实测误差、网格阶数、参考来源及工程适用限制见 [ACCURACY.md](ACCURACY.md)。

## 13. 稳态监测与一致条件网格研究

`include/lbm/convergence.hpp` 定义联合阈值与连续窗口计数，`run_foam_case` 共用于文件求解和圆柱验证案例。
`Solver`/`Solver3D` 构造、初始化、step/run 接口不变；逐步 Ma 护栏属于通用运行器，不会静默改变专用老案例的控制逻辑。
不启用 convergence 时仍保留总时间结束条件，且输出步与最后一步均保存。

监测间隔可独立于输出间隔设置；间隔为 0 时回退至输出间隔。速度和密度指标为：

```text
dU   = sqrt(sum_fluid |u(t)-u(t_previous_monitor)|² / max(sum_fluid |u(t)|²,1e-30))
dRho = sqrt(sum_fluid (rho(t)-rho(t_previous_monitor))² / max(sum_fluid rho(t)²,1e-30))
forceRange = max(max_window Cd-min_window Cd, max_window Cl-min_window Cl)
```

每个单相内部步记录力的上下界，下一窗口也包含上次末值，避免只比较两个端点漏掉窗口内的力振荡。
至少连续两个、默认五个完整窗口通过全部阈值，且各窗口起点不早于 minTime 和入口 ramp 结束时刻，才标记 converged。
窗口失败或出现非有限指标时连续计数清零；最后不足完整间隔的采样只报告数据，不累积通过次数。
无可用非零参考速度/长度或未标记障碍时不使用力系数判据；不能以此认证不存在参考面积的障碍阻力。

稳态停止会额外保存真实终止步，即使该步不在写盘间隔上；未达到阈值则输出 termination=endTime。
maxMach 在每步直接检查宏观速度数组，避免复制快照；computeSeconds 包含该护栏和逐步力采样，不包含完整采样诊断与写盘。
密度告警仍不作为硬终止；此配置只用于单相稳态问题，不适用于周期涡脱落或两相界面演化。

`lbm_cylinder_validation` 在三个网格上保持直径、密度、运动黏度、入口速度、Re、壁面模型和压力出口完全一致，
同步使用 dt 正比 dx²；另只加长出口距离作敏感性对照。各档采用相同物理监测时长和阈值，而非把“相同步数”误认为相同物理时长。
三档为非等比细化，只在阻力差同号且可解正阶数时求解实际格距比对应的观察阶数；不盲用 log2，也不保证已进入渐近区。
该研究针对本项目 Re=18 的通道工况，不宣称等价于 DFG Re=20 的自然出口基准。

## 14. 固定坐标压力探针与细网格研究

`sample_pressure_probes` 位于 `include/lbm/pressure_probes.hpp` 和 `src/pressure_probes.cpp`，
使用快照的 origin/spacing 将指定坐标变为格点坐标，不依赖 OpenFOAM cell 编号。
单相 `FoamCase::pressure_probes` 与文件 `pressureProbes ((x y z) ...);` 按列表顺序一一对应。
该列表在 SI 细化时原样保留，因此比较的是同一物理点，而非同一个数组下标。

每个活动方向取相邻中心点，局部坐标为 f；低端权重 1-f、高端权重 f，角点权重为各方向权重的乘积。
二维四点、三维八点；恰在节点上的零权重项不参与，二维 z 固定在单层中心。
插值 `rho-1` 再加回基准密度，最后用与写盘相同的 `UnitScale::pressure` 转换：

```text
p_lattice = rho / 3
p_SI      = referencePressure + densityScale * (dx/dt)^2 * (rho - 1) / 3
deltaP01  = p[0] - p[1]
```

正权重角点必须全部是有限正密度流体；否则报错，不删除固体点后重新归一化，不夹取最近流体点。
这只定义单元中心包围区域的插值，不能采样固壁或边界面外侧。暂不提供两相探针，避免漏掉相互作用压力项。
通用运行器在创建输出 writer 前校验初始探针，非法点不会清除上次结果；0、每个监测步和真实最终步均采样。
只有控制台 PROBES 行和 `FoamRunSummary::pressures`，不改变默认 OpenFOAM-only 文件输出。
探针只用于诊断，自动停机仍使用第 13 节的联合判据，不宣称压差已单独满足某个收敛阈值。

`--fine-study` 增加 D=12/16/24 和 D=16、L=9D 的对照，物理条件和监测阈值沿用原研究。
前后流体探针分别为 (0.004,0.006,0.0005)、(0.012,0.006,0.0005) m；
`deltaCp=deltaP/(0.5*rho0*U0^2)` 仅使用参考动压无量纲化，不是圆柱壁面压力系数分布。
分别对 Cd 和 deltaP 求网格差与出口敏感性；各自差不单调或阶数不可解时输出 unresolved。
精细网格不会自动消除模型、边界和时间误差，实测值及限制见 ACCURACY.md。

## 15. 可选入口正则化与边界敏感性

`SinglePhaseOptions::regularized_inlet` 默认为 false，对应文件 `inletBoundary zouHe`。
启用后仅在速度入口完成原有未知分布重构后调用 `detail::regularize_boundary`，
保留零、一、二阶原始矩，丢弃更高阶的独立格子模态；出口和内部 BGK/MRT 不变。
公式采用二阶 Hermite 投影思想，参见 [Latt–Chopard 原论文式 (10)](https://arxiv.org/pdf/physics/0506157)。
本项目实现是“Zou–He 完成分布 + 局部投影”，不是对论文中所有边界应力闭合方式的完整复现。

```text
rho  = sum_i f_i
j_a  = sum_i c_ia * f_i
P_ab = sum_i c_ia * c_ib * f_i
A_ab = P_ab - rho * delta_ab/3
f_i_regularized = w_i * [rho + 3*c_ia*j_a
                        + (9/2)*(c_ia*c_ib-delta_ab/3)*A_ab]
```

重复的 a/b 对活动空间方向求和。D2Q9/D3Q19/D3Q27 的相应各向同性关系保证低阶矩在舍入误差范围内不变。
这里 j 是原始分布动量：有 Guo 力时仍满足 j=rho*u-F/2，不能再用 rho*u 替换后重复加半步力。
投影会修改已知分布，不再具有默认 Zou–He 的“所有已知分布保持不变”性质；
但相对投影前的密度、动量与二阶矩不变，原有边界质量收支统计仍包含完整重构的增量。
它不是压力空间平均、不是全域正则化碰撞，也不保证分布正性、任意工况稳定或更高离散阶数。

`inletD2p=max |p_- - 2*p_0 + p_+|` 只使用同一入口面的相邻流体三点；跳过固体和入口间隙。
二维检查 y，三维检查 y/z；不除以 h²，因而不能跨网格直接当作物理二阶导数比较。
单位转换直接对密度二阶差分乘压力比例，不受 referencePressure 常量偏移影响。
`inletStencils` 提示有效样本数；没有入口或没有连续三点时数值为零不代表没有边界误差。

新增测试覆盖三种格子的投影守恒/幂等/平衡态、带力物理动量、出口完全不变，
以及 BGK/MRT 开放直通道的原入口与新入口速度误差和边界质量收支；还覆盖文件选择、细化保留和非法组合。
圆柱 `--boundary-study` 的交叉对照分别改变入口形状、数值闭合，最后只加长出口，避免一次改变多个因素。
抛物与均匀入口是不同物理工况；应比较同一剖面下两种闭合，而不是把二者 Cd 差称为算法误差。
该设计也遵循边界方法须按工况验证、不能假设某种方法总是最优的原则，见
[Latt 等直速度边界比较研究](https://journals.aps.org/pre/abstract/10.1103/PhysRevE.77.056703)。

## 16. 外部三角面与流固格链

**输入与检查**。在 `constant/lbmGeometry` 的 `solids` 列表中使用一个 `surface` 条目，指定 `constant/triSurface` 下的文件名。坐标变换为
`p_mesh = scale * Rz * Ry * Rx * p_file + translate`，角度为度，坐标与 blockMesh 缩放完毕后的网格一致。长度缩放不会自动把流体物性转换为 SI。

`src/triangle_surface.cpp` 先按文件长度和面数识别[二进制 STL](https://www.loc.gov/preservation/digital/formats/fdd/fdd000505.shtml)，避免 `solid` 文件头误判。ASCII STL 按 facet 解析。[OBJ](https://www.loc.gov/preservation/digital/formats/fdd/fdd000507.shtml) 根据顶点索引构造三角面，支持负索引、带纹理或法向索引的面，忽略材质与法向值。平面凸多边形作扇形剖分。不要输入曲线、自由曲面或未经三角化的复杂多边形。

焊接坐标完全相同的顶点，拒绝退化、重复三角面。每条无向边应恰好出现两次且方向相反。整体翻转不影响奇偶判别；局部翻面会报错。该检查不保证模型无自交、无重叠壳层，也不自动修补破面。建议在建模软件中先将相交零件布尔合并为封闭实体。

**距离与内外判别**。按包围盒最长轴对三角面重心做中位数剖分，构造[层次包围盒 BVH](https://www.pbr-book.org/4ed/Primitives_and_Intersection_Acceleration/Bounding_Volume_Hierarchies)。每个叶节点至多 8 个面。对每个格点按包围盒距离下界剪枝，投影在三角形内时取到平面的距离，否则取到三条线段的最小距离。包围盒内用双面射线交点奇偶性定符号，射线命中公共边或顶点则换方向重试。外正内负，表面点归入固体。

**格链求交**。对每条流体指向障碍的离散方向求解

```text
p + q (dx * c_i) = a + u (b-a) + v (c-a)
0 < q <= 1,  u >= 0,  v >= 0,  u + v <= 1
```

其中 a、b、c 是三角形顶点。取沿格链的首个交点 q，方向向量不归一化，所以轴向、面对角和体对角共用同一比例定义。即使距离场在棱角附近非线性，也不需要用两端距离猜测位置。`Solver3D` 的单相插值路径按迁移顺序读取稀疏 `WallLink` 表，把 q 代入第 12 节的 BFL 公式。后邻点不可用且 q 小于 0.5 时仍回退半格；`surfaceLinks` 和 `interpolationFallbacks` 分别记录读取数和回退数。半格模式和两相只使用体素掩膜。

**预处理与检查**。`lbm_voxelMesh` 把有符号距离和交点写成 OpenFOAM 风格的扩展字典 `constant/polyMesh/lbmVoxelMesh`。距离按补齐壁面后的 LBM 格点序（x 最快）排列，格链记录为 `(格点下标 方向编号 q)`，不是 OpenFOAM 的单元或面编号。模型变换后的顶点、格子类型、原点、步长、尺寸和原有固体掩膜共同标识缓存，另校验距离和格链内容。求解时原表面文件仍须保留。无缓存时自动在内存构造；缓存不匹配时报错，不静默采用旧边界。

`lbm_checkMesh` 复用网格及初始场检查，再按共享面的流体邻居遍历，检查出口能否从入口到达并报告孤立区域。检查统计不能代替网格收敛：两端都是流体的格链不会因穿过亚格薄壁而截断，薄片、桨叶、狭缝须细化后再算。该方法仅在均匀正交格子上嵌入静止表面，不改变原有 200 万格点上限。ParaView 显示的流体外表面仍为阶梯状。

## 17. 单相高阶碰撞与大涡模拟

**碰撞谱**。原来的 MRT 默认值和 BGK 路径不变。单相可用 `collision` 另选如下碰撞。格子速度、内存排列、宏观速度的半步力约定和剪切黏度关系不变。高阶指参与碰撞的矩，不表示空间离散阶数提高。

- `Regularized`：全流场先按第 15 节的二阶 Hermite 公式投影原始分布，保留质量、原始动量和二阶矩，再用 BGK 和 Guo 源项碰撞。与仅在入口处投影可以独立开关。
- `CentralMoment`：先加半步 Guo 源，以物理速度为中心，按密度归一化得到二阶矩张量 K。更新为 K* = cs² I + (1−1/τeff) [K−tr(K) I/d]，d 为维数。体积和高阶矩松弛率固定为 1。三阶及以上中心矩取等温独立高斯值（如 m220=cs⁴、m222=cs⁶）。按每轴的 0、+1、−1 速度做逆变换，再加剩余半步源项。D3Q19 将 D3Q27 角点值按容斥法加到三个对应面方向、减去三个轴方向并加到静止方向，保持各二维边缘分布；没有独立的体对角矩。
- `Cumulant`：只用于 D3Q27。采用同一二阶更新，将格子可表达的独立三至六阶累积量松弛至零，用 K* 全部两两配对恢复中心矩，例如 m220=Kxx Kyy+2Kxy²，m211=Kxx Kyz+2Kxy Kxz。与直接指定高阶中心矩不同，非平衡应力会进入四、六阶重构。这是固定高阶松弛谱的闭合，不是带独立高阶调参、梯度修正的完整高阶格式。

相关原理可对照[中心矩](https://arxiv.org/abs/1905.10182)、[D3Q19 中心矩](https://arxiv.org/abs/2010.01628)和[累积量构造](https://cs10.gp.rrze.fau.de/pycodegen/lbmpy/notebooks/04_tutorial_cumulant_LBM.html)。实际投影和松弛谱以 `src/advanced_collision.hpp` 为准。

**亚格子闭合**。每步在碰撞前用当前宏观速度算 Gij=∂ui/∂xj，S=(G+Gᵀ)/2，|S|=√(2 S:S)。采用中心差分，周期面绕回，开口单边差分，固壁用半格镜像近似（不使用 BFL 的亚格距离）。以下采用格子单位 Δ=1；τeff=τ+3νt，所有单相碰撞均使用局部 τeff，MRT 其余松弛率不变。输出时按当前时间层重新求 νt，SI 输出乘 Δx²/Δt。

- Smagorinsky：νt=(Cs Δ)² |S|。
- [WALE](https://doc.openfoam.com/2312/tools/processing/models/turbulence/les/rtm/WALE/)：令 D 为 G² 的对称无迹部分（二维补零到三维），a=S:S，b=D:D，则 νt=(Cw Δ)² b^(3/2)/(a^(5/2)+b^(5/4))，分母为零时取零。简单平行剪切中 G²=0。
- DynamicSmagorinsky：用 3^d 点盒式测试滤波（宽度 3Δ；固体、域外点剔除后重归一），帽号表示滤波。取 L=hat(uu)−hat(u)hat(u)，M=2Δ²[hat(|S|S)−9|hat(S)|hat(S)] 的无迹部分，局部计算 C=clip((L:M)/(M:M),0,Cs²)，退化时置零。νt=C Δ² |S|，不允许负耗散，不做时间或平面平均。
- 可选 van Driest 阻尼：以最近固壁的轴向网格路径距离 y（从半格起算）及局部剪切估计 y⁺≈y√(|S|/ν)，给 νt 乘 [1−exp(−y⁺/26)]²。滑移和远场外层不计作固壁。这不是求解壁面应力的对数律壁函数。二维开关可用于数值对照，不等同于三维湍流。

**外边界**。只覆盖掩膜流的横向外层，内部障碍仍用原反弹。滑移面保留切向迁移，只翻转法向速度；远场面仅把入射分布设为当前来流速度和参考密度的平衡分布。出口可选：

1. 默认压力重构，见第 12 节。对流出口对全部方向使用 (f*旧 + c f上游新)/(1+c)，c 为对流速度乘 Δt/Δx。它不固定静压，启动时应监测质量漂移。
2. 特征出口取 ρ(ux−Uref)=cs(ρ−ρref)，与已知分布给出的法向动量联立，按半步力修正密度再重构，并做二阶正则化。只近似法向声波的[特征边界](https://journals.aps.org/pre/abstract/10.1103/PhysRevE.78.046707)，不是多维无反射条件。
3. 可选吸收层：在出口前 N 列按 j=1…N，以强度 σ(j/N)² 混合来流平衡分布，增加的质量计入边界交换。网格细化会同步增加 N；σ 是每步的数值参数，需重新检查衰减。远场和吸收层都是外部储库，不要求域内质量恒定。

**统计**。`forceStart` 启用逐步采样，与输出间隔无关。力系数以 ρref Uref² A/2 归一，二维按单位厚度取 A=L，三维用指定面积或 L²。对去均值的 Cl，从低于 −0.5 倍波动 RMS 起寻找上穿零点并线性插值。RMS 大于 10⁻⁶、至少三个完整周期且各周期距均值不超过 15% 才给出频率和 St=fL/Uref，否则标记 unresolved。该方法用于单一稳定主周期，不能代替宽带谱分析。

## 18. 周期通道壁面应力和剖面统计

通用文件入口用 `periodicChannel true` 表示平行平板：x、z 不补固体层，碰撞后跨周期面迁移；y 各补一层静止固体，壁面距首层流体中心半格。周期性也传给 LES 梯度、测试滤波和导出导数。此处使用 LBM 专用配置，网格和场文件的 walls 仍是输入模板约定。只在单相 D3Q19/D3Q27 的掩膜推进中启用，普通几何、两相和全周期涡衰减不使用该模型。

### 壁面应力

`wallModel none` 沿用半格无滑移反弹。`Spalding` 为可选平衡壁面模型，采用 [Spalding 连续壁律](https://cpp.openfoam.org/v5/classFoam_1_1nutUSpaldingWallFunctionFvPatchScalarField.html) 的关系式，参数 κ=0.41，E=9.8。这里直接给 LBM 分布施加切向动量通量，不是把 OpenFOAM 的涡黏度边界值复制给流体：

```text
U = sqrt(ux² + uz²),  y = wallSampleLayer - 0.5,  nu = (tau - 0.5)/3
s = U/uTau,  a = kappa s
Y(s) = s + [exp(a) - 1 - a - a²/2 - a³/6]/E
s Y(s) = U y / nu
T = rho uTau² (ux,0,uz)/U
```

逐个壁面相邻格点按流体物理速度解单调方程。零速时 T=0；很小的 U y/ν 使用黏性极限 uTau²=νU/y。T 是流体传给壁面的力，作用于流体的符号相反。先沿切向位移做镜面迁移，再在目标格点对所有从壁面射入的方向施加 δfi=−18 wi (ci·T)。两种格子的入射半空间均满足 Σ wi cx²=Σ wi cz²=1/18、Σ wi cx cz=0。由对称性 Σ δfi=Σ cy δfi=0，Σ ci δfi=−T，遂保留质量和法向动量。LES 计算时对切向速度采用偶镜像、法向速度采用奇镜像，不再叠加无滑移剪切或 van Driest 阻尼。

只适用于静止、光滑、平直的平衡壁面，不用于移动壁、曲面、强分离或复杂压梯度。采样层默认为 1，也可从两壁分别向内取更高层；力始终施加在第一层，密度也取第一层。采样速度的代表性和局部平衡是假设；显示的 `nuT` 仍为内部 LES 闭合，不能直接用它反算施加的壁面应力。

### 统计与收支

`channelStart` 选择统计窗口，时间起点向上取整至更新步，包含该步到结束步的每一步，不受写盘间隔影响。每个 y 层在 x、z 和时间上在线累积均值、中心二阶矩和协方差。剖面按下壁至上壁顺序打印，y/h 范围为 (0,2)，h 为半通道高度。三个 RMS 是解析尺度的速度脉动，不包含亚格子方差。−u'v' 使用全局 y 方向，折叠上壁时需反转符号。

以单壁面积 A=nx nz、两壁合计流向力 Fx、体积平均密度 ρ 和窗口时间均值计算 uτ=√(|〈Fx〉|/(2A〈ρ〉))，Reτ=h uτ/ν。用全域驱动力 D=Σ(Fx,body+ρ ax) 替换 Fx 则得到 `driveReTau`。实际速度和剖面分别按 uτ 与黏性长度 ν/uτ 归一；平均壁面流向力为零时不输出无定义的壁单位剖面。控制台带 LU 后缀的量始终为格子单位。

`wallToDrive` 为 ΣFx/ΣD，表示多少驱动力被壁面平衡。逐步核对 ΔΣρux = D−Fx，`maxMomentumResidualLU` 是每步收支残差绝对值的最大值。窗口内总动量增量 `momentumChangeLU` 与合冲量 `netImpulseLU` 应一致；它们都可以不为零。动量守恒不等于流动已达到统计稳态。

## 19. CPU 双精度计算与并行

通过 `system/lbmDict` 中的 `threads` 或四种配置对象末尾的同名成员选择线程数，默认 1。不设置进程全局线程数。没有 OpenMP 时仍可构建串行程序。并行只在单次求解器调用内部进行，不允许不同调用方同时修改同一求解器。

### 时间层与缓存

单相每步结束时已由迁移后的分布求得密度和带半步力的物理速度，下一步在相同边界模式下直接复用。重新初始化、切换周期模式或更换顶盖速度时重新求矩。外部只要访问过可写 `grid()`，就可能长期持有分布引用，所以该实例后续每步都重新求矩；只读检查宜通过 const 引用访问。无力时跳过 Guo 源项构造和三维 MRT 全零源项的矩分解。全周期单相碰撞后直接向下一时间层写入分布；BFL 插值需读取邻格碰撞态，仍分两步执行。

动态 Smagorinsky 先计算各流体格点的应变张量和模长，再在邻域测试滤波时复用。张量与模长工作区随求解器保留，后者每格额外占用 8 字节。近壁阻尼仅在固体掩膜或周期方向改变时重建壁距。导出快照使用独立工作区按当前速度重算涡黏度，避免输出上一时间层的值。

两相迁移前，下一时间层的缓冲区暂存两组分伪势和重着色相场。每个流体分布由上游格点或本格点的反弹唯一覆盖，无需每步清空整块分布内存。固体分布不用于求矩。

### 并行边界

二维按行、三维按层静态分工，LES 按连续行分工。求矩、碰撞和迁移等存在依赖的阶段之间先同步；并行区内发生错误时在汇合后向调用方抛出。力、边界质量交换和限幅计数先局部统计，再按固定行或层次序合并。不同线程数采用相同求和顺序；与旧版逐格累加的力诊断可能有末位舍入差。

Shan–Chen 成对内力需同时写入格链两端，保持串行累加。滑移、远场与不规则固壁相交的迁移也保留串行路径。开放边界重构、文件读写等不计入并行内核。此版仍为单机 CPU 双精度计算，未改动对外的分布函数布局。
