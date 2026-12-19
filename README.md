# D2Q9 / D3Q19 / D3Q27 LBM C++ 示例项目

这是一个同时支持二维和三维的格子玻尔兹曼方法示例项目。原有 D2Q9
接口和案例保持不变，并新增 D3Q19 单相与 D3Q27 两相求解器。项目包含：

- 周期剪切波 `periodic shear wave`
- 顶盖驱动方腔流 `lid-driven cavity`
- 细管两相驱替 `capillary displacement`
- 液滴撞击固体表面并反弹 `droplet impact`
- 文件导入几何的单相障碍流 `imported geometry flow`
- 文件导入几何的两相驱替 `imported geometry displacement`
- D3Q19 三维顶盖驱动方腔流
- D3Q19 三维体素障碍流
- D3Q27 三维体素两相驱替
- D3Q27 三维液滴撞击与铺展
- STL/OBJ 导入、三维体素化和简化艇体绕流
- 单相正则化、中心矩与 D3Q27 累积量碰撞，三种 LES 闭合及绕流、通道、涡衰减验证
- 二维、三维单双相求解器支持 OpenMP 与 AVX2 双精度计算，带独立 CPU 性能基准

所有案例仅按输出间隔保存 OpenFOAM 网格与完整场时间序列，不再生成 SVG，统一写入项目根目录下的 `result` 文件夹。
`result` 与 `src` 同级；程序使用编译期写入的绝对路径，因此从 VSCode 运行或直接双击 exe 都会输出到同一个位置。

## 从案例文件驱动通用 LBM 求解器

现在可以修改案例目录中的网格、初始场和配置运行不同仿真，不必修改或重新编译案例 C++。
提供 Windows 原生命令，使用 OpenFOAM ASCII 字典和场文件的明确子集：

```powershell
.\scripts\build_vs2022.bat
.\bin\lbm_blockMesh.exe -case .\cases\channel2d
.\bin\lbm_setFields.exe -case .\cases\channel2d
.\bin\lbm_solver.exe -case .\cases\channel2d
```

`lbm_blockMesh` 只生成网格，不修改 `0/`；`lbm_setFields` 按区域修改已有初始场；`lbm_solver` 只读取输入并计算。
手工编辑 `0/` 后可直接运行求解器，**不要再执行 setFields，否则其字典会重新赋值**。
改变网格单元数后，应重建网格并把旧非均匀初始场恢复成 `uniform`，再执行 setFields；旧列表长度不匹配会报错。

```text
cases/channel2d/
  system/blockMeshDict    网格顶点、单元数、边界
  system/setFieldsDict    默认值和区域赋值
  system/lbmDict          格子、碰撞、松弛时间、两相及多孔参数
  system/controlDict     endTime、deltaT 和 writeInterval
  constant/lbmProperties 可选单相 SI 标定：密度、运动黏度、参考压强
  constant/lbmGeometry   可选解析固体或外部三角面与坐标变换
  constant/triSurface/   外部 STL/OBJ 模型
  constant/polyMesh/     points、faces、owner、neighbour、boundary
  0/U                   初始三分量速度及速度边界
  0/rho                 初始密度及密度边界，可用 0/p 替代
  0/alpha.A             两相时必须提供的组分密度分数
  0/porosity            可选材料孔隙度，默认 1
  0/solid               可选固体掩膜，0 为流体、1 为固体
```

结果写到 `result/openfoam/channel2d/lbm.foam`，不会覆盖输入案例的 `0/` 和网格。重复求解仍覆盖同名结果。
不同输入目录的末级名称应不同，否则它们对应相同结果目录。

提供十一个模板：

| 案例目录 | 模型 | 可修改内容 |
| --- | --- | --- |
| `cases/channel2d` | D2Q9 单相圆柱绕流 | 192×96 网格，曲面插值反弹；格子单位，Re=18 |
| `cases/cylinder2d_si` | D2Q9 单相物理单位圆柱绕流 | 192×96 网格，0.024 m × 0.012 m，Re=18；SI 输入输出 |
| `cases/droplet2d` | D2Q9 封闭两相液滴 | sphereToCell 半径、相分布、湿润参数 |
| `cases/displacement3d` | D3Q27 三维驱替 | 入口相分数、boxToCell 多孔区 |
| `cases/closed3d` | D3Q19 三维封闭域 | 20³ 网格，正反向初始速度层；观察剪切流随时间衰减 |
| `cases/colorWetting2d` | D2Q9 颜色梯度静滴 | 下壁接触角、表面张力、界面锐化 |
| `cases/colorDisplacement3d` | D3Q27 颜色梯度驱替 | 纯 A 驱替纯 B，定速入口、定压出口和多孔区 |
| `cases/hull3d` | D3Q19 单相艇体绕流 | STL/OBJ、尺寸、姿态、流速、曲面反弹 |
| `cases/cylinderWake2d` | D2Q9 圆柱涡街 | Re=100，中心矩、滑移侧面、对流出口、升阻力与频率 |
| `cases/sphereLes3d` | D3Q27 球体绕流 | Re=60，累积量、WALE、远场侧面、特征出口 |
| `cases/channelWall3d` | D3Q27 周期平板通道 | 体力驱动、Spalding 壁面模型、WALE、摩擦雷诺数与剖面统计 |

运行 `lbm_blockMesh` 重建网格后，需运行一次 `lbm_setFields` 应用区域初值。例如：
`channel2d` 把圆柱写入 `0/solid`，`closed3d` 把初始速度层写入 `0/U`。
直接运行求解器只会读取当前 `0/`，不会自动执行区域赋值。
在 ParaView 中打开 `result/openfoam/channel2d/lbm.foam`，确认 Mesh Regions 中启用了 `internalMesh`，
点 `Apply` 和 `Reset Camera`，
跳到时间 6000 或 12000；用 `Surface` 表示并选择 `speed` 着色，固定色标范围约为 `0..0.035`，
即可看到圆柱两侧的加速区及后方低速尾流。切换到 `vorticity` 的 `Z` 分量，
使用发散色表并固定范围 `-0.2..0.2`，可区分圆柱上下符号相反的剪切层。
若想看流线，选中原始 `lbm.foam` 体网格，添加 `Stream Tracer`，矢量选 `U`；
若过滤器无法使用单元场，先添加 `Cell Data to Point Data` 再接 `Stream Tracer`。
将种子线放在圆柱上游、跨过通道高度。后期流场趋于稳定，时间动画变化较小；流线显示的是流动路径，
不是随时间移动的粒子。`closed3d` 是有限初始扰动的衰减实验，不是持续驱动流；用切片显示 `vorticity` 更合适。
`channel2d` 仍是格子单位案例，单独改变格点数不能视为网格收敛验证。SI 案例的等物理条件细化见下节；低雷诺数流动不保证出现交替脱落涡街。

### 单相尾流与 LES

在项目根目录运行。以下命令用模板重置初值，修改过的初场请先保留副本。

```powershell
foreach ($case in "cylinderWake2d", "sphereLes3d") {
    .\bin\lbm_blockMesh.exe -case ".\cases\$case"
    .\bin\lbm_setFields.exe -case ".\cases\$case"
    .\bin\lbm_checkMesh.exe -case ".\cases\$case"
    .\bin\lbm_solver.exe -case ".\cases\$case"
}
.\bin\lbm_les_validation.exe
```

最后一条命令独立生成 `taylorGreen3d`（三向周期、WALE）和 `channelLes3d`（流向与展向周期、体力驱动、动态 Smagorinsky 和近壁阻尼）。这两种周期初场由 C++ 构造，文件入口仍不解析 cyclic patch。

用 ParaView 打开 `result/openfoam/<案例名>/lbm.foam`，关闭 Skip Zero Time，勾选 internalMesh 和所需字段。圆柱用 `vorticity` 的 **Z 分量**，固定发散色标 `[-0.012,0.012]`，播放 10000 至 18000 步即可看到交替涡街。球体用法向 Z、位置 z=12 的 Slice 看 `speed`（0 至 0.045）。LES 案例还可查看 `nuT`（仅亚格子运动黏度，不含分子黏度）。

单相 `system/lbmDict` 可选项如下。旧案例默认 MRT，不启用 LES 和吸收层，两相仍只用 MRT 或 BGK。

| 项 | 可选值和约束 |
| --- | --- |
| `collision` | `MRT`、`BGK`、`Regularized`、`CentralMoment`、`Cumulant`（仅 D3Q27）；体内碰撞与 `inletBoundary regularized` 相互独立 |
| `lesModel` | `none`、`Smagorinsky`、`DynamicSmagorinsky`、`WALE`。前两种 Smagorinsky 用 `Cs`（默认 0.16，动态模型为上限），WALE 用 `Cw`（默认 0.5），系数范围 (0,1] |
| `wallDamping` | 默认 `none`；启用 LES 后可用 `vanDriest`，只对混合长度做近壁阻尼 |
| `lateralBoundary` | 默认 `noSlip`，可选 `slip`、`farField`；覆盖 y、三维 z 外侧的填充壁层，不改内部障碍物。输入 walls 仍按下文固壁格式给出 |
| `outletBoundary` | 默认 `pressure`；可选 `characteristic` 或 `convective`，后者用 `convectionSpeed`（默认 0.05，SI 为 m/s，换算到格子须在 (0,1]） |
| `spongeCells` | 出口上游吸收层宽度，默认 0。启用时 `spongeStrength` 默认 0.05，范围 (0,1]。层内不应有障碍物；不能将吸收区当作未扰动尾流测量区 |
| `forceStart` | 从指定时间起逐步统计升阻力、升力波动及涡脱落频率，未指定则不统计；须有障碍物和非零参考速度。SI 为秒。三维可用 `referenceArea` 指定投影面积（SI 为 m²），默认参考长度平方 |

远场、吸收层和两种新出口都要求 `openBoundary velocityPressure;`，保留出口标量 fixedValue 作为参考值，新出口不强制定压。除对流出口外，这些选项要求均匀来流。低反射近似对正入射小扰动有效，不能保证所有流况无反射。算法和验证范围见 [LBM.md 第 17 节](LBM.md) 与 [ACCURACY.md 第 12 节](ACCURACY.md)。

### 周期平板通道

与旧的 `channelLes3d` 程序算例不同，`channelWall3d` 可直接改文件。下面从模板副本运行，保留原始 `0/`。第一次执行复制，后续重跑只需执行所需步骤。

```powershell
$case = ".\build\channelWall3d"
Copy-Item -LiteralPath .\cases\channelWall3d -Destination $case -Recurse
.\bin\lbm_blockMesh.exe -case $case
.\bin\lbm_setFields.exe -case $case
.\bin\lbm_checkMesh.exe -case $case
$log = .\bin\lbm_solver.exe -case $case
$log
```

- `periodicChannel true;` 是本求解器的专用开关：只接受完整的三维单相矩形体，x、z 方向周期，y 两端为静止平板。输入网格仍用 walls，速度为零、标量零梯度。它不解析任意 OpenFOAM cyclic patch，不支持内部障碍、入口、出口或 BFL。关闭此开关时仍按原有边界运行。
- `wallModel Spalding;` 用近壁流体速度计算壁面应力，要求 LES，不与 `wallDamping vanDriest` 叠加。`wallSampleLayer` 默认为 1，从两壁分别向内数，不能超过流体层数的一半。改为 `wallModel none;` 并移除采样层设置可对照普通半格反弹。两种模式均可用 D3Q19 或 D3Q27，切到 D3Q19 时须把 Cumulant 改为支持的碰撞模型。
- `setFieldsDict` 中的 `channelProfile` 在默认赋值后、区域覆盖前初始化 U。`centerSpeed` 为基准剖面中心速度，`perturbation` 为扰动幅值，均按输入速度单位。删除这个子字典可改用普通初场。
- `channelStart 6001;` 表示从第 6001 步开始逐步采样，SI 模式填秒。零表示从第一次更新开始；省略则不统计。不要同时启用稳态提前停止。控制台输出 `ReTau`、`wallToDrive`、动量收支、各层平均速度和脉动。统计量定义见 [LBM.md](LBM.md) 第 18 节。

在 ParaView 打开 `result/openfoam/channelWall3d/lbm.foam`，选 internalMesh，关闭 Skip Zero Time，添加法向 Z、z=10 的 Slice。用 `speed` 查看流向速度分层，用 `U` 的 Y 分量和发散色标观察横向扰动。结果目录只保存 OpenFOAM 数据。

可选 DNS 对照：从 [Lee 与 Moser 的 Reτ≈180 数据页](https://turbulence.oden.utexas.edu/channel2015/content/Data_2015_0180.html) 取得 `LM_Channel_0180_mean_prof.dat` 和 `LM_Channel_0180_vel_fluc_prof.dat` 放在同一目录，例如 `build\channelDns`。用上面的控制台输出运行：

```powershell
$log | python .\scripts\compare_channel.py .\build\channelDns
```

脚本只依赖 Python 标准库，要求偶数个流体层，只比较 DNS 采样范围内的剖面。两种壁面模式做对照时，用不同末级目录名分别运行以保留两组结果。数值和局限见 [ACCURACY.md](ACCURACY.md) 第 13 节。

### 导入三维模型

在项目根目录用 PowerShell 运行下面的命令。案例为固定艇体、来流沿 +X 的低雷诺数通道启动流。计算域为 64×24×24，艇长 28 格。首次运行复制输入，后续修改 `build/hull3d` 中的工作副本。

```powershell
$case = 'build/hull3d'
if (!(Test-Path $case)) { Copy-Item cases/hull3d $case -Recurse }
foreach ($tool in 'surfaceCheck','blockMesh','setFields','voxelMesh','checkMesh','solver') {
    & ".\bin\lbm_$tool.exe" -case $case
    if ($LASTEXITCODE) { throw "$tool failed" }
}
```

替换模型时把封闭的 STL 或 OBJ 放进工作副本的 `constant/triSurface/`，在 `constant/lbmGeometry` 中保留文件头并修改：

```text
solids
(
    surface
    {
        file hull.obj;
        scale 1;
        rotate (0 0 0);
        translate (24 12 11);
    }
);
```

先绕模型原点按 X、Y、Z 顺序旋转（度），再统一缩放和平移到网格坐标。模型单位是毫米而网格单位是米时用 `scale 0.001;`。例如模型长轴沿 +Y，要把 +Y 转为 +X，可用 `rotate (0 0 -90);`。文件名含空格需加双引号。改变艇长后也应更新 `system/lbmDict` 的 `referenceLength`，该值用于计算参考 Re 和力系数。

- `lbm_surfaceCheck.exe 模型路径` 可直接检查原文件；`-case` 则报告变换后的包围盒。支持 ASCII/二进制 STL、OBJ 三角面与平面凸多边形。顶点必须闭合且相邻面绕序一致；复杂面建议先三角化。模型须完全位于计算域内，避开进出口及相邻单元。
- `lbm_voxelMesh` 在已有网格与有效初始场上生成 `constant/polyMesh/lbmVoxelMesh`，不改写 `0/`。模型、网格、掩膜或格子类型变化后需重跑它；没有缓存时 `lbm_solver` 会在内存中计算，仍可直接使用原来的三步流程。改变网格尺寸后先恢复匹配的初始场。
- `lbm_checkMesh` 校验网格和案例，报告流体数量、入口到出口的面连通性、交点比例和预计回退数。包围盒最短边不足 6 格会警告；薄翼、狭缝等细节仍要单独检查。仅改入口速度时可直接重跑 `lbm_solver`。
- 单相 D3Q19/D3Q27 使用 `wallBoundary interpolated;` 启用格链与三角面的直接求交结果。`halfway` 可作对照。三维两相只使用固体体素，不启用 BFL。当前每个案例只接收一个表面文件，不能与解析几何混用。

在 ParaView 打开 `result/openfoam/hull3d/lbm.foam`，勾选 `internalMesh`，取消 `Skip Zero Time`。添加 `Slice`，原点设为 (24 12.5 11)、法向 (0 1 0)，沿 Y 方向查看并隐藏原始体网格。选 `speed`，固定色标为 0 到 0.0082，播放时间序列。查看流线可在原始体网格上接 `Cell Data to Point Data` 和 `Stream Tracer`，矢量选 `U`，种子线从 (3 12 2) 到 (3 12 22)，在非零时刻查看。

该案例没有自由远场、螺旋桨或湍流模型，不能用于预测真实航行阻力。模型限制和验证见 [LBM.md 第 16 节](LBM.md) 与 [ACCURACY.md 第 11 节](ACCURACY.md)。

### 颜色梯度两相案例

在项目根目录运行以下 PowerShell 命令。首次复制模板后，修改工作副本即可重算；仅改 `lbmDict` 时可以直接重跑求解器。

```powershell
New-Item -ItemType Directory -Force build/phase2 | Out-Null
foreach ($name in 'colorWetting2d', 'colorDisplacement3d') {
    $path = "build/phase2/$name"
    if (!(Test-Path $path)) { Copy-Item "cases/$name" $path -Recurse }
    .\bin\lbm_blockMesh.exe -case $path
    .\bin\lbm_setFields.exe -case $path
    .\bin\lbm_solver.exe -case $path
}
```

用 ParaView 打开对应的 `result/openfoam/<案例名>/lbm.foam`，选择 `internalMesh` 和 `alpha.A`，取消跳过零时刻，固定色标为 [0,1] 后播放。
二维案例从同一个半圆开始，可将 `contactAngle` 设为 60、90 或 120 比较末态铺展宽度。三维案例先用 `Slice`，法向 (0 0 1)、原点 (12 6 4)，沿 Z 方向观察 A 相从左向右穿过多孔区。切换到 `porosity` 可看到 x=10 到 14 的低孔隙度区域。

`system/lbmDict` 在 `model twoPhase;` 下可选 `twoPhaseModel colorGradient;`。格子单位的 `surfaceTension` 控制毛细应力（默认 0.01），`recoloring` 控制界面锐化（默认 0.7），`contactAngle` 是从 A 相一侧量的静态角（默认 90 度）。不能同时指定 `interactionStrength` 或 `wallAdhesion`。不指定模型时仍用 `shanChen`。这组示例适用于低马赫数、两相体密度接近的流动，不是实际气液密度比或 SI 参数标定。实测结果见 [ACCURACY.md](ACCURACY.md) 第 10 节。

### 单相精度升级与物理单位

新模板建议先复制到工作目录，避免 `setFields` 把版本控制中的均匀初值改成大列表：

```powershell
Copy-Item .\cases\cylinder2d_si .\build\cylinder2d_si -Recurse
.\bin\lbm_blockMesh.exe -case .\build\cylinder2d_si
.\bin\lbm_setFields.exe -case .\build\cylinder2d_si
.\bin\lbm_solver.exe -case .\build\cylinder2d_si
```

该模板运行 0.75 s（12000 格子步），入口在前 0.15 s 平滑启动。结果位于 `result/openfoam/cylinder2d_si/lbm.foam`；
用 `speed` 的 `0..0.07` m/s、`vorticity` 的 Z 分量约 `-400..400` 1/s 查看。它是启动瞬态，最后一帧不代表已经收敛。

存在 `constant/lbmProperties` 时启用 **仅单相** SI 模式，网格坐标为米、`deltaT` 为秒：

```text
referenceDensity 1000;
kinematicViscosity 6.666666666666667e-6;
referencePressure 0;
referenceLength 0.004;
```

此时 `0/U` 的 dimensions 为 `[0 1 -1 0 0 0 0]`，`0/rho` 为 `[1 -3 0 0 0 0 0]`，
`0/p` 为 `[1 -1 -2 0 0 0 0]`；`solid/porosity` 仍无量纲。`tau` 必须省略，由 `nu`、`deltaT` 和网格间距推导。
`p` 是相对 `referencePressure` 标定的等温弱可压压强，不是独立求解的不可压压力。
无 `lbmProperties` 的旧案例仍使用格子单位。SI 不适用于当前两相模型。

单相 `system/lbmDict` 可使用：

```text
openBoundary velocityPressure;
wallBoundary interpolated;
inletProfile uniform;
inletBoundary zouHe;
inletRampTime 0.15;
maxMach 0.1;
densityWarning 0.01;
```

`velocityPressure` 默认仅重构未知分布：入口 U 固定、rho/p 零梯度；出口 U 零梯度、rho/p 固定。
可选 `inletBoundary regularized` 在入口重构后投影到二阶矩空间，保留质量、原始动量和应力矩，更新全部入口分布以去掉高阶模态。
该选项仅限单相 velocityPressure，支持 D2Q9/D3Q19/D3Q27；不修改碰撞模型、壁面或出口，不是对输出压力作平滑。
默认 `zouHe` 保留旧结果；使用 legacy 时请省略 inletBoundary 或保留 zouHe，不支持与 regularized 混用。
`legacy` 保留旧入口/出口算法。`inletProfile parabolic` 仅限二维 velocityPressure 模式，指定入口速度表示连续抛物剖面的平均速度；入口平滑启动也仅用于单相。
单元中心采样后的离散平均会有小的积分偏差；完整均匀 H 格高入口的平均因子为 `1+1/(2*H²)`，未静默改变旧剖面的归一化。
单相 `bodyForce` 为单位体积力，`acceleration` 为加速度，两者相加；SI 模式分别用 N/m³、m/s²，否则为格子单位。
默认没有体力。通用单相 `maxMach` 在初始及每个内部步检查，超限终止；密度波动在监测步超阈值仅告警，不会伪装成收敛。

`wallBoundary interpolated` 要求 `constant/lbmGeometry`，例如：

```text
solids
(
    cylinder { centre (0.008 0.006 0.0005); radius 0.002; axis (0 0 1); }
);
```

支持 `sphere`（centre/radius）、无限长 `cylinder`（centre/radius/axis）、`box`（min/max）的并集。
解析固体与 `0/solid` 合并；单相内部用有符号距离做 BFL 曲面插值反弹，额外掩膜固体没有距离时回退半格反弹。
**ParaView 的导出网格仍为体素阶梯面**，数值曲面插值不等于导出了贴体曲面网格。

保持物理几何、速度、黏度、总时间不变的细化命令（源模板的 `0/` 必须仍为 uniform）：

```powershell
.\bin\lbm_refineCase.exe -case .\cases\cylinder2d_si -output .\build\cylinder2d_si_r2 -factor 2
.\bin\lbm_blockMesh.exe -case .\build\cylinder2d_si_r2
.\bin\lbm_setFields.exe -case .\build\cylinder2d_si_r2
.\bin\lbm_solver.exe -case .\build\cylinder2d_si_r2
```

细化倍率为 2..8，活动方向格点数乘倍率，`deltaT` 除倍率平方，步数及输出间隔乘倍率平方，因此保持 `tau`、Re 和物理采样时间。
目标目录必须不存在；不自动覆盖输入，不重采样非均匀初场，不支持任意 polyMesh 或多块网格的细化。
二维加密两倍计算量约增至 16 倍，三维约 32 倍（未计 I/O）。解析解、参考数据和已验证误差见 [ACCURACY.md](ACCURACY.md)。

### 稳态检查与圆柱网格对照

默认仍计算到 `endTime`。单相可在 `system/lbmDict` 中显式启用联合稳态判据：
下面的 minTime=2 s 示例需要先将 SI 案例 endTime 延长至例如 12 s；原模板的 0.75 s 不能覆盖这一检查时间。

```text
convergence
{
    enabled true;
    interval 1600;
    minTime 2;
    consecutiveWindows 5;
    velocityTolerance 1e-4;
    densityTolerance 1e-6;
    forceTolerance 1e-3;
}
```

`interval` 是监测步数，与 `writeInterval` 独立；0 表示沿用输出间隔。`minTime` 使用案例时间单位（SI 为秒），
且检查窗口必须整体越过该时间和入口启动段。速度、密度相邻监测帧的相对 L2 变化，以及窗口内 Cd_ref/Cl_ref 的最大跨度必须同时达标，
连续满足指定次数后才提前结束；不足一个完整间隔的尾段不算通过窗口。无障碍或无非零参考速度时不检查力系数。
收敛时即使不在写盘步也保存最后一帧；未收敛会明确输出 `termination=endTime`，不把最后帧称为稳态。
这不是非定常流的停止准则，两相暂不支持。改变 interval 会改变判据的时间尺度，因此物理对照时要保持监测时长一致。
`lbm_refineCase` 会同步缩放显式 convergence.interval，保留 minTime 的物理值。
通用单相求解器现在每个内部步都检查 maxMach，不能再靠减小输出频率漏过速度超限。

新增一个与 `cylinder2d_si` 使用相同物理流体、直径及入口的验证程序：

```powershell
.\bin\lbm_cylinder_validation.exe
.\bin\lbm_cylinder_validation.exe --study
.\bin\lbm_cylinder_validation.exe --fine-study
.\bin\lbm_cylinder_validation.exe --boundary-study
.\bin\lbm_cylinder_validation.exe --inlet-profile parabolic --inlet-boundary regularized
.\bin\lbm_cylinder_validation.exe --diameter 16 --length 6 --end-time 12
```

默认运行直径 16 格的单个案例；`--study` 顺序计算直径 8/12/16 格及 12 格、加长至 9D 的出口对照。
`--fine-study` 则使用 12/16/24 格，以及 16 格、总长 9D 的出口对照。研究模式互斥，不能同时指定 diameter/length。
三档均为 Re=18、tau=0.52、相同速度入口/压力出口和 BFL，按扩散尺度减小 dt；它们不是 DFG 2D-1 的完整复现。
length 表示通道总长与直径之比；同一网格、长度重跑覆盖同名结果。
结果只写 `result/openfoam/cylinder_validation_d<直径格数>_l<长度比>/lbm.foam`，含初始场。
控制台 STUDY 行分别给出阻力系数和固定流体点压降的网格差与出口长度敏感性；任一工况未收敛则研究返回错误，不报告有效收敛阶。
单次验证未收敛也返回非零退出码；通用 `lbm_solver` 的默认按总时间计算行为不变。
此验证程序直接构造宏观初场调用通用运行器，原有 blockMesh/setFields/solver 文件流程继续保留。

`--boundary-study` 固定 D=16、L=6D，运行均匀/抛物入口与 zouHe/regularized 的四种组合，
再对抛物+regularized 组合计算 L=9D；只可额外指定 end-time，不允许覆盖剖面或入口算法。
单次运行及普通/细网格研究可指定 `--inlet-profile uniform|parabolic` 和 `--inlet-boundary zouHe|regularized`。
非默认组合在结果案例名后加 `_parabolic` 和/或 `_regularized`，避免不同物理边界互相覆盖；默认旧名称不变。
每次 VALIDATION 行同时记录剖面、入口算法和采样平均速度 sampledMeanU，避免将改变入口工况当成纯网格细化。

单相监测新增 `pRange`、`inletD2p` 和 `inletStencils`，单位与压力场一致（SI 为 Pa）。
inletD2p 是连续入口上切向三点压力二阶差分绝对值的最大值，不除以格距平方；三维同时检查 y/z 方向。
它用于观察网格尺度交替起伏，也包含真实曲率，不是压力误差或收敛判据；stencils=0 表示没有可用三点组。
实测均匀入口下正则化只有限改善，不能代替合理的近壁入口剖面；详细对照与限制见 ACCURACY.md 第 9 节。

### 固定位置压力探针

单相 `system/lbmDict` 可设置有序列表（省略或空列表表示禁用）：

```text
pressureProbes
(
    (0.004 0.006 0.0005)
    (0.012 0.006 0.0005)
);
```

坐标与输入网格一致，SI 为米；二维 z 必须是网格中心平面。`cylinder2d_si` 已包含上述两点。
在初始、监测步及最终步打印 `PROBES` 行，`p[0]`/`p[1]` 按列表顺序编号；恰有两点时打印 `deltaP01=p[0]-p[1]`。
压力与导出 `p` 使用同一状态方程，SI 为 Pa（含 referencePressure），非 SI 为格子压力。
探针不受写盘间隔影响，不新增 CSV、SVG 或探针文件；C++ 调用者可读取 `FoamRunSummary::pressures` 中的最终值。
ParaView 仍可用完整 `p` 场查看压力分布。

二维采用双线性、三维采用三线性插值；只允许流体单元中心之间的插值。
越界、非有限坐标、固体内或正权重插值节点包含固体都会报错，不偷偷移动探针或跨固体平均。
它不是壁面压力外推，不能直接代替 DFG 圆柱前后表面压差；两相压力含相互作用项，本轮暂不开放两相探针。
`lbm_refineCase` 保留这些物理坐标，不随格点数缩放。探针当前用于诊断，不新增自动停机判据。

### 输入范围与边界

- 网格必须是轴对齐、活动方向等间距的正方形/立方体体素，可含挖空的固体区域；二维为一层 z 单元，前后面必须 `empty`，z 厚度可独立设置。
- 导入原生 `polyMesh` 会根据单元中心重新映射编号，支持外部 OpenFOAM `blockMesh` 生成的多块共形均匀网格；不支持非均匀加密、斜网格、曲面单元、内部零厚度挡板、周期 patch 或任意非结构网格。矩形包围盒含填充固体格点最多 200 万个。
- 自带 `lbm_blockMesh` 支持一个标准轴对齐 `hex`、`simpleGrading (1 1 1)`、空 `edges`/`mergePatchPairs`，以及命名为 `walls`、`inlet`、`outlet`、`frontAndBack` 的边界。它不是完整 OpenFOAM blockMesh 的替代品。
- 左侧入口：网格 `patch`，U 为 `fixedValue uniform (ux 0 0)`；默认 legacy 模式的 rho（或 p）和两相 alpha.A 也用统一 fixedValue，右侧出口的 U/rho/alpha.A 为 `zeroGradient`。单相和颜色梯度模型可设 `openBoundary velocityPressure;`，入口 rho 为 `zeroGradient`，出口 rho 为 `fixedValue`，U 和两相 alpha.A 的边界类型不变。颜色梯度开口须为自由流单元，入口为均匀速度。封闭域可以没有入口出口。外部网格的 patch 名称不限，类型和方向仍须符合上述条件。
- 静止固壁：网格 `wall`，U 为 `noSlip` 或零速度 `fixedValue`，标量为 `zeroGradient`。两相接触角通过 lbmDict 的 `contactAngle` 设置，只有 Shan-Chen 使用 `wallAdhesion`；尚不解析 OpenFOAM 接触角边界类型或移动壁面。原有顶盖、液滴碰撞专用 exe 保留原算法。
- 可选 `0/solid` 使用单元中心的 0/1 标量掩膜；`setFieldsDict` 可用 `boxToCell`、`sphereToCell` 赋值。标为 1 的格点从输出流体网格中去除，界面使用静止反弹边界；入口和出口不能标为固体。它不改变输入 `constant/polyMesh`，也不是亚网格曲面边界。
- `0/U`、`0/rho`（或 `0/p`）、`0/alpha.A` 支持 `uniform` 与 `nonuniform List<...>`，列表必须与输入网格单元数量一致；支持行注释、块注释、带引号的字典名。不支持 binary/gzip、宏引用、`#include`、`#codeStream` 或表达式，遇到会报错。
- 未启用 SI 时，字段必须声明无量纲 `dimensions [0 0 0 0 0 0 0]`；几何坐标保持输入数值，**仅缩放几何不会自动标定物理单位**。SI 单相字段维度按上节设置。
- 格子单位下 p 是理想部分压强，转换为 `rho = 3*p`；SI 换算见 LBM.md。rho 和 p 同时存在时内部与固定边界值都必须一致。两相由 rho 和 alpha.A 构造 rhoA/rhoB；入口和内部场的 alpha.A 均允许 [0,1]，纯相无需添加极小底密度，流体总密度必须为正。rhoA/rhoB、phase、pBulk 为派生输出，不是本入口的独立输入变量。
- `setFieldsDict` 支持 `defaultFieldValues`、`boxToCell`、`sphereToCell` 和 `volScalarFieldValue`/`volVectorFieldValue`，区域按单元中心选择，后面的区域覆盖前面的区域，保留字段的边界字典。

修改 `system/controlDict` 的 `endTime` 和 `writeInterval` 控制计算与输出；只支持 `startTime 0`、`writeControl timeStep`。格子模式要求 `deltaT 1`；SI 模式 `endTime` 必须为正 `deltaT` 的整数倍，`writeInterval` 始终为步数。
修改 `system/lbmDict` 可选择 singlePhase/twoPhase、D2Q9/D3Q19/D3Q27、BGK/MRT、tau/tauA/tauB。
两相共用 bodyForce、contactAngle、recoloring、poreDiameter、darcyDrag、forchheimerDrag；Shan-Chen 另支持 interactionStrength、wallAdhesion；单相支持 Guo 体力/加速度，但暂不支持多孔阻力。

两相 legacy 入口按指定物理速度作半步力修正，出口逐方向复制上游 A/B 分布。颜色梯度 velocityPressure 重构混合分布，入口指定 A 分数，出口复制上游 A 分数。两相 `lbm_solver` 在初始时刻及监测步打印 `massA/B`、`momentum`、`maxAlphaA`、`coreCells`、`mixedCells`、`interfaceWidth`、`negativePopulations`、`limitedCells`。最后两项分别是当前负分布数、最近一次碰撞的保正修正格数，不是累计次数。两相 `maxMach` 取监测时刻的最大值。

观察液滴时，用 ParaView 查看固定色标 [0,1] 的 `alpha.A`。质量不变不代表液滴仍存在，需结合 `coreCells`（A 相分数大于 0.5 的格数）与相场图判断。`cases/droplet2d` 显式设置 `recoloring 0.65`；设置为 0 可对照不锐化的结果。模型和诊断限制见 [LBM.md](LBM.md) 第 4 节。

宏观初始场被重建为平衡分布（带力单相和两相均作半步源项修正），因此本入口是初始化求解，**不是保存全部分布函数的精确断点续算**。

安装了 OpenFOAM 时，也可以使用其 `blockMesh -case ...` 和 `setFields -case ...` 准备符合上述范围的 ASCII 文件，再运行 `lbm_solver`。
本项目不依赖 OpenFOAM 安装；所实现语法参考 [blockMesh 文档](https://doc.cfd.direct/openfoam/user-guide-v14/blockmesh) 和 [场文件说明](https://www.openfoam.com/documentation/user-guide/2-openfoam-cases/2-2-basic-inputoutput-file-format)。

## OpenFOAM 结果查看

十个案例均默认启用。运行方式和 `output_interval` 不变，初始步、采样步和最后一步均保存。
每次运行生成 `result/openfoam/<案例源文件名>/lbm.foam`，控制台会打印完整路径。
从 VSCode 或双击 exe 启动均使用同一项目结果根目录。同一案例重跑会覆盖网格并清理上次登记的时间步，因此缩短计算时间也不会混入旧帧。
不要同时运行同一个案例的多个进程。旧版本的运行编号子目录保留，但新结果不再写入其中。

```text
result/openfoam/geometry_displacement/
  lbm.foam
  constant/polyMesh/{points,faces,owner,neighbour,boundary}
  system/controlDict
  0/{U,speed,vorticity,p,rho,porosity,rhoA,rhoB,alpha.A,alpha.B,phase,pBulk}
  300/...
  600/...
```

在 ParaView 中打开 `lbm.foam`，点击 Apply，选择场并播放时间序列。三维输出包含全部体素，可在 ParaView 中查看切片或等值面。

**查看 0 时刻：**选中原始 `lbm.foam` 读取器，在 Properties 搜索 `Skip Zero Time`（必要时开启齿轮高级选项），取消勾选并 Apply。
该选项会忽略整个 `0/` 目录，并非求解器没有保存初始场。如果时间仍从第一个采样步开始，点击读取器的 Refresh/Refresh Times；仍不更新时删除该数据源并重新打开，首次 Apply 前取消勾选该选项。
更新后跳到第一帧，时间应为 0。输出文件不能控制 ParaView 客户端的 `Skip Zero Time` 偏好设置。
同一案例重新计算后，也需要刷新或重新打开读取器，避免显示旧网格或缓存场。

| 文件 | 含义 |
| --- | --- |
| `U` | 三分量混合物速度，二维第三分量为零；速度大小可在 ParaView 选择 Magnitude |
| `speed` | `U` 的模长，可直接用于着色 |
| `vorticity` | 相对输入几何坐标的离散旋度；紧邻固体和外边界采用单边差分，其余采用中心差分 |
| `divergence` | 相同差分规则计算的速度散度，SI 模式单位为 1/s |
| `rho`、`p` | 总密度和等温压强；格子模式 `p = rho / 3`，SI 模式按参考压强换算 |
| `porosity` | 求解器实际使用的孔隙度；单相 `P` 按普通流体处理，因此为 1 |
| `rhoA`、`rhoB` | 两相组分密度 |
| `alpha.A`、`alpha.B` | 密度分数 `rhoA/(rhoA+rhoB)` 和其补数，作为本模型的饱和度代理量 |
| `phase` | 两相序参量 `(rhoA-rhoB)/(rhoA+rhoB)` |
| `pBulk` | 均匀体相压强。Shan-Chen 含伪势项，颜色梯度模型等于 `p=rho/3`，均不含完整界面应力 |

未启用 SI 的旧案例仍输出无量纲场，时间目录名为计算步数；SI 单相案例输出米、秒、m/s、kg/m³、Pa，涡量/散度为 1/s，时间目录名为物理秒数。
不同本征密度流体的真实体积饱和度不能直接等同于密度分数；纯相中保留的微量另一组分也不会被强行截成 0 或 1。

固体格点从流体网格中去除，流固界面形成 `walls`。几何入口/出口分别形成 `inlet`/`outlet`，其他外表面为 `outer`；二维前后面为 `empty`。
这些文件用于后处理，非空场边界采用 `calculated` 并保存邻接单元值，**不是 OpenFOAM 续算案例**，不将周期条件、移动壁面速度、润湿力等转换为有限体积求解边界条件。
案例不再生成 SVG，也不缓存用于 SVG 渲染的动画帧。显式 CSV/VTK 和 SVG 库接口仍保留供自定义调用。场文件在计算过程中写入，中途停止时已写完的时间步仍可读取；历史 SVG 文件不会被自动删除。

库调用：初始化后构造一次 writer，网格只写一次，后续快照只写场。改变网格或重跑时重新构造 writer。
导出器用 `.lbm-times` 登记自己生成的时间步，重跑仅逐文件清理这些时间目录中的已知场文件；不会递归删除案例目录。
案例根目录的用户文件保留。若旧时间目录含未知文件，程序报错而不删除；没有导出器清单的既有网格或时间目录也不会直接覆盖。

```cpp
lbm::OpenFoamWriter output(lbm::openfoam_result_path("my_case"), solver.openfoam_snapshot());
output.write(0, solver.openfoam_snapshot());
solver.step();
output.write(1, solver.openfoam_snapshot());
```

实现遵循 OpenFOAM 的 [polyMesh 说明](https://www.openfoam.com/documentation/user-guide/4-mesh-generation-and-conversion/4.1-mesh-description)
和 [场文件格式](https://www.openfoam.com/documentation/user-guide/2-openfoam-cases/2-2-basic-inputoutput-file-format)。

可选第三方兼容性检查：在安装了 `vtk` 的 Python 环境运行
`python scripts/validate_openfoam.py result/openfoam`。该脚本实际读取各个时间步，检查网格、场数组和两相分数之和；
正常编译与运行不需要 Python、VTK 或 OpenFOAM。C++ 自动测试另行验证正体积、面朝向、连通性及原始场值映射。

## 构建与测试

默认编译版本为 `RelWithDebInfo`。

```powershell
.\scripts\build_vs2022.bat
```

也可以手动运行：

```powershell
cmake -S . -B build -DCMAKE_BUILD_TYPE=RelWithDebInfo
cmake --build build --config RelWithDebInfo
```

编译产物目录统一为：

```text
bin/                      exe, dll, pdb
lib/   lib, exp
```

所有编译版本共用项目根目录的 `bin/` 和 `lib/`，不会创建版本子目录。切换编译版本时建议使用 `cmake --build build --config Debug --clean-first` 等方式完整重建，避免复用另一个版本的同名程序。

默认碰撞模型为 MRT。原有 D2Q9 构造函数和时间步接口不变；三维通过
`Solver3D`、`TwoPhaseSolver3D` 和独立配置新增。需要切回 BGK 时，可在相应配置中设置：

```cpp
lbm::SolverConfig config;
config.collision_model = lbm::CollisionModel::BGK;

lbm::TwoPhaseConfig two_phase_config;
two_phase_config.collision_model = lbm::CollisionModel::BGK;

lbm::Solver3DConfig config_3d;
config_3d.collision_model = lbm::CollisionModel::BGK;
```

可单独运行 `bin/lbm_two_phase_tests.exe` 检查不同松弛时间的动量、体力、纯相、出口、多孔阻力和长期静滴。数值测试不生成仿真结果；OpenFOAM 格式测试在 `build/openfoam_test_output` 下保留小网格验证文件：

```powershell
.\scripts\test_vs2022.bat
```

### CPU 多线程与向量化

在案例的 `system/lbmDict` 顶层可独立选择线程数与碰撞内核，例如：

```text
threads 8;
cpuKernel auto;
```

默认 1 线程，内核默认 `auto`。只改这两个参数时，已有网格和初场无需重新生成，直接运行
`bin\lbm_solver.exe -case cases\hull3d` 即可。启动信息中的 `threads` 为请求数，
实际并行度还受网格行数、层数和 OpenMP 运行时限制。先比较 1、4、8 线程的
`fluidMLUPS`；小网格可能受同步开销影响，线程越多不一定越快。

四种 C++ 求解器配置均支持 `config.threads = 8;`，合法范围为整数 1 至 256。
CMake 默认检测 OpenMP；可用 `cmake -S . -B build -DLBM_ENABLE_OPENMP=OFF` 后重新构建纯串行版，
恢复时改成 `ON`。未编入 OpenMP 时只接受 1 线程，C++ 可调用
`lbm::openmp_enabled()`（头文件 `lbm/parallel.hpp`）查询。

| cpuKernel | C++ 配置 `config.cpu_kernel` | 行为 |
| --- | --- | --- |
| `auto` | `lbm::CpuKernel::Auto` | 构建、CPU 和系统支持 AVX2 时使用四格双精度碰撞，否则自动回退 |
| `scalar` | `lbm::CpuKernel::Scalar` | 强制原逐格碰撞，仍可使用多个线程 |
| `avx2` | `lbm::CpuKernel::AVX2` | 明确要求 AVX2，不可用时报错 |

启动日志的 `cpuKernel` 为解析后的实际选择。障碍旁和行尾不足四格时局部回退。
可用 `lbm::avx2_available()` 查询支持情况；CMake 选项 `-DLBM_ENABLE_AVX2=OFF` 可排除向量内核，
与 OpenMP 开关独立。切换机器不必为 `auto` 模式手工改案例。

```powershell
.\bin\lbm_parallel_tests.exe
.\bin\lbm_benchmark.exe mrt 32 1 scalar
.\bin\lbm_benchmark.exe mrt 32 1 avx2
.\bin\lbm_benchmark.exe mrt 32 8 auto
```

基准参数为 `模型 计时步数 [线程数 [内核]]`，支持 `d2`、`mrt`、`les`、`dynamic`、`color`、`shan`。
只打印吞吐量、进程峰值内存和场校验值，不写案例结果。实测与复现条件见 [ACCURACY.md 第 14、15 节](ACCURACY.md)。

## 运行

```powershell
.\bin\lbm_periodic.exe
.\bin\lbm_cavity.exe
.\bin\lbm_capillary.exe
.\bin\lbm_droplet.exe
.\bin\lbm_geometry_flow.exe
.\bin\lbm_geometry_displacement.exe
.\bin\lbm_d3_cavity.exe
.\bin\lbm_d3_geometry_flow.exe
.\bin\lbm_d3_geometry_displacement.exe
.\bin\lbm_d3_droplet.exe
```

输出文件：

```text
result/openfoam/periodic_shear/lbm.foam
result/openfoam/lid_driven_cavity/lbm.foam
result/openfoam/capillary_displacement/lbm.foam
result/openfoam/droplet_impact/lbm.foam
result/openfoam/geometry_flow/lbm.foam
result/openfoam/geometry_displacement/lbm.foam
result/openfoam/d3_lid_driven_cavity/lbm.foam
result/openfoam/d3_geometry_flow/lbm.foam
result/openfoam/d3_geometry_displacement/lbm.foam
result/openfoam/d3_droplet_impact/lbm.foam
```

ParaView 显示建议（颜色由所选色带决定）：

- 单相案例：选择 `U` 的 Magnitude 查看流速。
- 细管两相驱替：选择 `alpha.A`，范围固定为 0 到 1。
- 液滴撞击：选择 `alpha.A` 或 `phase` 观察界面。
- 固体障碍：显示 `walls` 边界。
- 多孔介质：用 `porosity` 查看区域分布。
- 三维案例：在 ParaView 中添加 Slice 查看 XY、XZ 或 YZ 截面。

## 几何文件

几何案例默认读取 `geometry/channel_obstacle.geom`。也可以在命令行传入其他文件：

```powershell
.\bin\lbm_geometry_flow.exe .\geometry\channel_obstacle.geom
.\bin\lbm_geometry_displacement.exe .\geometry\channel_obstacle.geom
```

`.geom` 是等宽字符网格。文件第一行对应物理上边界，最后一行对应物理下边界；空行会被忽略。

```text
.  自由流体
#  固体或障碍物，使用静止反弹边界
I  左边界固定速度入口
O  右边界零梯度出口
P  多孔流体区；单相按普通流体，两相使用 Darcy/Forchheimer 阻力
```

每行字符数必须相同，`I` 只能出现在最左列，`O` 只能出现在最右列。障碍物曲线以格点阶梯边界近似，网格越密，形状分辨率越高。

三维几何使用 `.geom3d`。首行声明尺寸，随后按 `z` 从小到大列出切片；
每个切片中的第一行仍对应物理上边界：

```text
LBM_GEOMETRY_3D 24 12 8
SLICE 0
########################
...
SLICE 1
########################
I.............PPPPP....O
...
```

字符含义与 `.geom` 相同，入口仍限制在 `x = 0`，出口限制在
`x = nx - 1`。三维默认文件为 `geometry/channel_obstacle.geom3d`：

```powershell
.\bin\lbm_d3_geometry_flow.exe .\geometry\channel_obstacle.geom3d
.\bin\lbm_d3_geometry_displacement.exe .\geometry\channel_obstacle.geom3d
```

## VSCode

可直接使用任务：

1. `Terminal -> Run Build Task -> VS2022 Build`
2. `Terminal -> Run Task -> Run D2Q9 Example`
3. `Terminal -> Run Task -> Run Lid Driven Cavity`
4. `Terminal -> Run Task -> Run Capillary Displacement`
5. `Terminal -> Run Task -> Run Droplet Impact`
6. `Terminal -> Run Task -> Run Imported Geometry Flow`
7. `Terminal -> Run Task -> Run Imported Geometry Displacement`
8. `Terminal -> Run Task -> Run D3Q19 Cavity`
9. `Terminal -> Run Task -> Run D3 Geometry Flow`
10. `Terminal -> Run Task -> Run D3 Geometry Displacement`
11. `Terminal -> Run Task -> Run D3 Droplet Impact`
