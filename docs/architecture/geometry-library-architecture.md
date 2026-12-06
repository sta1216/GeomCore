# GeomCore：通用计算几何与 CAD 曲面内核的 C++ 库 —— 架构设计

| 项 | 内容 |
| --- | --- |
| 文档版本 | 2.1（架构评审稿） |
| 日期 | 2026-11-06 |
| 项目代号 | GeomCore（仓库 `ai_geometry`，命名空间 `geom`，宏前缀 `GEOM_`） |
| 状态 | 待评审 |
| 范围 | 架构、分层、关键决策（ADR）、契约与质量属性；**不含**实现代码与项目排期 |
| 读者 | 架构组、核心开发、构建/测试基础设施负责人、下游集成方（Python/机器人/CAD 前端/曲面建模） |

| 版本 | 日期 | 变更 |
| --- | --- | --- |
| 1.0 | 2026-10-31 | 初稿：通用计算几何 + 网格处理库 |
| 2.0 | 2026-11-06 | 主战场调整为「通用计算几何 + **CAD 曲面内核**」：新增曲线曲面、B-rep 拓扑与建模、SSI、网格化、容忍建模容差体系；能力矩阵、里程碑、风险与 ADR 重排 |
| 2.1 | 2026-11-06 | 质量保障独立成体系：新增测试策略文档，§12 增加分层、覆盖率/变异门槛、负向用例与里程碑测试出口 |

---

## 0. 摘要（TL;DR）

1. **双主战场**：通用计算几何（精确谓词、三角剖分、多边形布尔、空间索引、网格处理）与 **CAD 曲面内核**（B-rep 拓扑、NURBS/解析曲面、曲面求交 SSI、B-rep 布尔、圆角/抽壳、网格化、质量属性）。
2. **8 层单向依赖**（L0 基础设施 → L1 数值核心 → L2 图元与曲线曲面 → L3 空间索引 → L4 结构几何与网格 → L5 建模内核与组合算法 → L6 互操作 → L7 工具）；B-rep 与网格布尔同在 L5、互不依赖，仅通过「网格化契约」交互（ADR-013）。
3. **精度分层**：符号判定走「过滤 → 自适应精确 → 精确数域」漏斗；**谓词只承诺符号正确**。排列/三角剖分/多边形布尔等组合结构的拓扑一致性只依赖符号，坐标输出允许 double 近似。
4. **容忍建模是 B-rep 的一等公民**：顶点/边/面/实体带显式容差，容差参与缝合、网格化与布尔判定，但**不与精确谓词混用**；两者边界是架构契约（ADR-014）。
5. **图元/曲线曲面按标量 + 维度泛型；精度内核只在算法入口注入**，不在类型上病毒式扩散（ADR-002）。
6. **批量数据用 SoA 视图、拓扑编辑用 handle 索引、所有权显式**；查询路径零分配、零虚函数、零异常。
7. **核心零强制依赖**，C++20 基线；`geom::core` 纯头文件，B-rep/算法以编译库交付并显式实例化常见标量；**只有 C API 承诺 ABI 稳定**。
8. 质量策略是「性质测试 + 变形测试 + 差分参考 + 结构化模糊 + 不变量校验」五件套；**曲面求交与 B-rep 布尔是最高风险项**，以可诊断失败替代静默错误；网格化以「水密 + 偏差有界」为硬契约。

---

## 1. 驱动因素、目标与非目标

### 1.1 架构驱动因素（按优先级）

| 优先级 | 驱动因素 | 含义 | 落地手段 |
| --- | --- | --- | --- |
| 1 | 正确性 / 鲁棒性 | 退化输入不得产生拓扑自相矛盾的输出，也不得静默给出错误结果 | 精确谓词、显式退化策略、`Result` 诊断、不变量校验 |
| 2 | 性能 | 与专用手写代码同量级；尾延迟可预测；可扩展到大输入 | 过滤谓词、SoA、BVH/SAH、零分配热路径、确定性并行 |
| 3 | 可组合性 | 算法可被复用、组合、替换；用户可注入自定义标量/索引 | concepts 扩展点、算法为自由函数模板、显式 context |
| 4 | 可移植 / 可构建 | Windows / Linux / macOS / WASM；无缝接入 CMake/vcpkg/Conan | 零强制依赖、CMake 导出配置、编译选项矩阵 |
| 5 | 可演化 | 十年尺度的 API 与 ABI 演进 | 分层隔离、inline 版本命名空间、C API 稳定层、ADR 流程 |

### 1.2 质量属性场景（可验收）

| # | 场景 | 期望响应 | 度量 |
| --- | --- | --- | --- |
| QA-1 | 输入 10 万个顶点、含共线与重合边的多边形执行布尔并 | 输出合法多边形（无自交、洞结构正确），面积误差在阈值内 | 相对面积误差 ≤ 1e-12；单线程 ≤ 80 ms |
| QA-2 | 4 线程并发对同一只读 `BVH` 做 100 万次射线查询 | 无数据竞争，结果与串行一致 | TSan 干净；每线程结果哈希一致 |
| QA-3 | 输入含 NaN/Inf 或索引越界的三角网 | 在 API 边界被拒绝，返回 `Errc::non_finite` / `Errc::index_out_of_range` | 不崩溃、不产生部分写入 |
| QA-4 | 100 万三角形网格构建 BVH 并做 800 万条射线查询 | 构建与查询达到预算 | 构建 ≤ 350 ms（单线程）；≥ 8 M ray/s/核 |
| QA-5 | 输入 closed 2-manifold 的两网格做布尔差 | 输出 closed 2-manifold、定向一致 | 流形性/水密性校验通过；欧拉特征符合预期 |
| QA-6 | 升级 minor 版本 | 源码兼容，废弃项有迁移说明 | 编译全部示例与下游快照；`-Werror` 下无新告警 |
| QA-7 | 同一输入在 Windows/Linux/macOS + MSVC/GCC/Clang 运行 | 声明为 D0 的算法输出逐位一致 | 规范化输出哈希一致 |
| QA-8 | 两个 5002 面棱柱（共 10,004 面）执行布尔差 | 输出有效 B-rep；网格化后水密；体积守恒 | 体积相对误差 ≤ 1e-9；单线程 ≤ 5 s |
| QA-9 | 相切/重合面/共边等退化 SSI 语料（≥ 200 例） | 要么给出拓扑可缝合的交线，要么返回可诊断失败 | 无效输出 0 例；每例附诊断码 |
| QA-10 | 10 万面 B-rep 网格化 | 水密、无翻转、偏差有界 | 弦高 ≤ 用户容差；共享边采样逐点一致 |
| QA-11 | 质量属性（体积/质心/惯性矩）对比 OCCT 参考 | 数值一致 | 相对误差 ≤ 1e-6 |
| QA-12 | 带 1e-6 缝隙的装配做缝合 | 缝隙被桥接或明确拒绝 | 缝合后容差链自洽；拒绝时给 gap 位置与量值 |
QA-1 的 80 ms 目标在当前夹具上不可达（段枚举本身 242 ms）；实测 920-970 ms，ADR-0040 提议改为 1,000 ms 并等待 owner 批准，本表暂不改门槛。

### 1.3 非目标（明确不做，避免范围蔓延）

- 不做渲染、GPU 管线、着色器；不做运行时反射与插件 ABI。
- 做 B-rep 曲面内核，但**不做参数化特征树/历史回放、装配约束求解、STEP/IGES 解析**（属于应用层或后续适配器）；不做「全局精确有理 SSI」的承诺，曲面求交以「区间认证 + 容差」交付。
- 不提供「全局 epsilon」；不承诺浮点几何在任意退化输入下的精确坐标（只承诺符号与拓扑）。
- 不强制依赖 Eigen / GMP / TBB / Boost；不做隐式精度降级。
- 不当「算法百科全书」：每个能力面必须通过性能与维护成本门槛（见 §16 里程碑出口条件）。

### 1.4 可验证假设（影响面标注）

| # | 假设 | 若不成立的影响 | 验证方式（里程碑） |
| --- | --- | --- | --- |
| A1 | 主战场是「通用计算几何 + CAD 曲面内核」双主线（2026-11-06 已确认） | 若退回单主线，可裁剪 §8.5–8.12 与 curves/surfaces/brep 模块，路线图收缩两个里程碑 | 已完成（用户确认） |
| A2 | 2D 与 3D 是主战场，N 维仅凸包/最近邻等有限能力 | L2 维度泛型需扩张，算法成本显著上升 | M1 API 评审 |
| A3 | 用户接受「拓扑精确 + 坐标近似 + 显式容差」的组合契约 | 若要求坐标也逐位精确，需引入精确坐标输出与区间类型，API 与性能大幅变化 | M1 文档评审 |
| A4 | 主流目标平台支持 SSE2/NEON，且不启用 `-ffast-math` / FTZ | 谓词误差界失效，需关闭 SIMD 路径或改精确后端 | M0 CI 矩阵 |
| A5 | 测试期允许引入 CGAL/Manifold 作差分参考（不随产品分发） | 差分测试需自建参考实现，测试成本上升 | M0 法务/合规确认 |
| A6 | 接受容忍建模：B-rep 实体带显式容差，几何精度由容差契约保证而非逐位精确 | 若要求严格精确 B-rep，需引入精确有理曲面求交，性能与工期数量级上升 | M2 设计评审 |
| A7 | 测试期可用 OCCT 作 B-rep 差分参考（LGPL，仅测试，不进产物） | 需自建参考或降低 B-rep 差分覆盖 | M0 合规确认 |

---

## 2. 架构原则

| 编号 | 原则 | 说明与强制方式 |
| --- | --- | --- |
| P1 | 单向分层 | 只能依赖更低层；`tools/check_layers` 解析 include 图，CI 阻塞违规 |
| P2 | 精度与容差显式化 | 谓词零容差（符号精确）；建模容差（B-rep 实体容差、焊接、网格化）是一等显式参数，按尺度归一化并写入结果报告 |
| P3 | 核心零依赖 | L0–L4 只依赖 C++ 标准库；可选后端经编译开关隔离 |
| P4 | 视图优先、所有权显式 | 输入用 `std::span`/view，输出用调用方缓冲区或返回值；禁止隐式拷贝大对象 |
| P5 | 热路径约束 | 查询/谓词路径：无虚函数、无堆分配、无异常抛出、无 `std::function` |
| P6 | 确定性 | 算法声明确定性等级 D0/D1/D2；默认 D1（拓扑一致），D0 需显式开启 |
| P7 | 失败可诊断 | 可失败操作返回 `Result<T, Error>`；错误携带类别与最小上下文，不抛裸异常 |
| P8 | 组合优于继承 | 算法是自由函数模板；状态放进显式 `Options`/`Context`；无类层次继承 |
| P9 | 编译期成本预算 | 单模块头文件编译 ≤ 0.5 s/TU；聚合头 ≤ 2 s/TU；算法库显式实例化 |
| P10 | 每个模块有 fitness function | 依赖规则、不变量、性能预算、ABI 检查均有可执行守护 |
| P11 | 单一几何真相源 | B-rep 是 CAD 形态的权威表示；网格由网格化派生。反向的网格→B-rep 仅作近似重建，必须标记 lossy 并给误差 |

---

## 3. 总体架构

### 3.1 逻辑视图：分层

```
┌────────────────────────────────────────────────────────────────────────────┐
│ L7  工具与验证      bench · fuzz · oracle(差分参考) · viz-debug · dashboard  │
├────────────────────────────────────────────────────────────────────────────┤
│ L6  互操作          io(STL/OBJ/PLY/glTF) · C API(geom_c) · pybind11 绑定     │
│                     Eigen 零拷贝适配 · WASM 构建产物                          │
├────────────────────────────────────────────────────────────────────────────┤
│ L5  建模内核与组合算法 B-rep：NURBS/解析曲面 · SSI · 布尔 · 圆角/抽壳/偏移 ·  │
│                     网格化 · 质量属性 · 缝合 │ mesh boolean · SDF/MC · 体素化  │
├────────────────────────────────────────────────────────────────────────────┤
│ L4  结构几何与网格  convex hull · Delaunay/CDT · polygon triangulation ·     │
│                     2D arrangement(DCEL) · polygon boolean · halfedge mesh ·  │
│                     simplification · remeshing · winding number              │
├────────────────────────────────────────────────────────────────────────────┤
│ L3  空间索引与查询  BVH · KD-tree · R-tree(STR) · uniform grid ·             │
│                     nearest/raycast/overlap · broad-phase pair reporting     │
├────────────────────────────────────────────────────────────────────────────┤
│ L2  图元与曲线曲面  Point/Vector/Box/Segment/Triangle · NURBS 曲线/曲面 ·     │
│                     解析曲面(平面/柱/锥/球/环面) · Transform · predicates      │
├────────────────────────────────────────────────────────────────────────────┤
│ L1  数值核心        scalar traits · interval/affine filter · expansions ·    │
│                     exact rational/bigfloat adapter · SoS · scale context    │
├────────────────────────────────────────────────────────────────────────────┤
│ L0  基础设施        config/compiler detect · Result/Error · precondition ·   │
│                     span helpers · handle · arena/allocator · hash · meta    │
└────────────────────────────────────────────────────────────────────────────┘
                           依赖方向：只允许向下（↓），禁止反向与跨层回路
```

### 3.2 模块目录与职责

| 模块 | 层 | 职责 | 关键类型/接口 | 交付形态 |
| --- | --- | --- | --- | --- |
| `geom/core` | L0 | 配置、错误、断言、handle、arena、元编程 | `Result<T>`, `Error`, `Handle`, `Arena` | header-only |
| `geom/numeric` | L1 | 标量 traits、区间过滤、精确谓词、精确数域、SoS | `sign_orient2d/3d`, `ExactReal` concept, `ScaleContext` | header-only（精确后端可选编译） |
| `geom/primitives` | L2 | 图元、仿射变换、基础几何函数 | `Point<T,D>`, `Box<T,D>`, `Triangle3<T>`, `Affine<T,3>` | header-only |
| `geom/curves` | L2 | 直线/圆弧/椭圆/NURBS 曲线：求值、导数、反求、弧长 | `NurbsCurve<T>`, `Arc3<T>` | header-only |
| `geom/surfaces` | L2 | 解析曲面（平面/柱/锥/球/环面）、NURBS 曲面、Bézier 片 | `NurbsSurface<T>`, `Plane`, `Cylinder`, `Cone`, `Sphere`, `Torus` | header-only |
| `geom/index` | L3 | 空间索引与查询 | `Bvh`, `KdTree`, `RTree`, `Grid` | 编译库（显式实例化） |
| `geom/cgeom` | L4 | 计算几何与网格结构 | `delaunay2`, `polygon_boolean`, `HalfedgeMesh`, `simplify` | 编译库 |
| `geom/brep` | L5 | B-rep 拓扑、建模算子、SSI、布尔、圆角/抽壳、网格化、质量属性、缝合 | `Solid`, `Face`, `Edge`, `tessellate`, `boolean_op` | 编译库 |
| `geom/algo/*` | L5 | 网格布尔、SDF/Marching Cubes、体素化、偏移 | `mesh_boolean`, `sdf`, `voxelize` | 编译库 |
| `geom/io` | L6 | 网格/多边形序列化 | `read_stl`, `write_obj`, `read_ply` | 编译库 |
| `geom/capi` | L6 | C ABI 门面 | `geom_mesh*`, `geom_solid*` 不透明句柄 | 编译库（唯一 ABI 承诺） |
| `geom/adapters` | L6 | Eigen/Python/其他后端适配 | `Eigen::Map` 互转、pybind 模块 | 编译库（可选依赖） |
| `geom/experimental` | — | 未承诺稳定的 API | 任意 | 编译库（不保证兼容） |

### 3.3 依赖矩阵（只允许 ✔）

| 使用方 \ 被依赖 | core | numeric | primitives | curves | surfaces | index | cgeom | brep | algo | io | capi | adapters |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| core | ✔ | | | | | | | | | | | |
| numeric | ✔ | ✔ | | | | | | | | | | |
| primitives | ✔ | ✔ | ✔ | | | | | | | | | |
| curves | ✔ | ✔ | ✔ | ✔ | | | | | | | | |
| surfaces | ✔ | ✔ | ✔ | ✔ | ✔ | | | | | | | |
| index | ✔ | ✔ | ✔ | | | ✔ | | | | | | |
| cgeom | ✔ | ✔ | ✔ | | | ✔ | ✔ | | | | | |
| brep | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | | | | |
| algo | ✔ | ✔ | ✔ | | | ✔ | ✔ | | ✔ | | | |
| io | ✔ | ✔ | ✔ | | | | ✔ | | | ✔ | | |
| capi | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | ✔ | |
| adapters | ✔ | ✔ | ✔ | | | | | ✔ | | | | ✔ |

`algo` 内部再分 `detail/`，允许同层互调，但禁止反向 include 上层。禁止在公开头文件中 include 任何第三方头（唯一例外：`adapters/` 与可选精确后端，且用编译开关隔离）。

### 3.4 运行视图：三种典型数据流

```
(1) 批处理流水线（Python/C++ 离线）
    文件 → io 解析 → 校验(有限性/索引/规模) → 索引构建 → 算法 → 不变量校验 → 序列化
(2) 交互查询（机器人/前端）
    加载一次 → 只读索引 → 每帧 N 次 raycast/overlap/nearest → 无分配、无锁
(3) 网格编辑（前端/工艺）
    halfedge 网格 → 局部编辑(handle 失效检测) → 重建索引(refit/rebuild) → 布尔 → 结果校验
(4) 曲面建模（CAD 内核）
    B-rep Solid → 建模算子(布尔/圆角/抽壳/偏移) → SSI + 面分割 → 修复/缝合
              → 校验(欧拉-庞加莱/水密/定向) → 网格化(水密) → 渲染/仿真/下游
```

### 3.5 部署视图

| 形态 | 内容 | 说明 |
| --- | --- | --- |
| 头文件库 | `geom::core`（L0–L2） | 轻量集成，编译期即可用；不含重量算法 |
| 静态/动态库 | `geom::brep` + `geom::algo` + `geom::io` + `geom::capi` | 显式实例化 float/double；控制编译时间与二进制体积 |
| CAD 宿主集成 | `geom::capi` 暴露 B-rep 不透明句柄；STEP/IGES 由外部适配器转换 | 内核不内置 CAD 交换格式解析（见 §1.3） |
| WASM | 同上（无异常、无线程变体） | 供 Web 端几何预览 |
| Python wheel | pybind11 绑定 + buffer protocol | 零拷贝接 NumPy |

### 3.6 4+1 视图映射

| 视图 | 关注 | 章节 |
| --- | --- | --- |
| 逻辑 | 分层、模块、依赖 | §3.1–3.3 |
| 运行 | 数据流、线程、内存所有权 | §3.4, §6, §9 |
| 开发 | 目录、构建、编码规范 | §11, 附录 A |
| 部署 | 库形态、包管理、跨平台 | §3.5, §11 |
| 场景 | 质量属性验收 | §1.2, §12 |

---

## 4. 数值与鲁棒性架构（核心）

几何库的成败首先取决于「退化输入下是否还讲道理」。本章是全部算法的公共地基。

### 4.1 三层精度漏斗

```
sign(orient2d(a,b,c))
 ├─ A  float 过滤：float 计算 + 静态误差界 │err│ > bound ? ── 符号可信 ──▶ 返回   （经验占比最大）
 ├─ B  double 过滤：1× 求值 + 误差界                        ── 符号可信 ──▶ 返回
 ├─ C  自适应精确：Shewchuk 展开式（误差自由变换）           ── 符号可信 ──▶ 返回
 └─ D  精确数域：有理数/大浮点（可选后端）                    ────────────▶ 返回
```

| Tier | 实现 | 触发条件 | 相对成本 | 说明 |
| --- | --- | --- | --- | --- |
| A | `float` 求值 + `static errbound` | 绝大多数输入 | 1× | 以 float 求值（需处理上溢/下溢）；标量本身为 `float` 时跳过本层 |
| B | `double` 求值 + 误差界 | A 失败 | ~1.5× | 主流路径，通常覆盖 >99% |
| C | 误差自由变换 + 展开式求和 | B 失败（近退化） | ~10–50× | 只计算符号，按需扩展 |
| D | `ExactReal` 适配（有理数/大浮点） | C 失败或用户强制 | 100–1000× | 编译期开关，默认仅在 arrangement/布尔分类启用 |

设计约束：
- 误差界必须由谓词实现自己声明，不依赖编译器优化假设；实现文件强制 `#pragma`/编译选项关闭浮点收缩（`-ffp-contract=off`，MSVC `/fp:precise`）。
- 32 位 x86 必须走 SSE2（`-mfpmath=sse`），禁止 x87 扩展精度进入误差界推导。
- 禁止在库内全局修改舍入模式/FTZ/DAZ；若用户外部启用，文档明确「精确性保证失效」。
- FMA 允许使用，但误差界按「有 FMA」与「无 FMA」两套常量分别推导，并在 CI 两种编译下验证符号一致。

### 4.2 谓词契约

| 谓词 | 语义 | 承诺 |
| --- | --- | --- |
| `sign_orient2d(a,b,c)` | 三角形有向面积符号 | 符号 100% 正确；量值不保证 |
| `sign_incircle(a,b,c,d)` | d 相对过 a,b,c 圆的内外 | 同上 |
| `sign_orient3d(a,b,c,d)` | 四面体有向体积符号 | 同上 |
| `sign_insphere(a,b,c,d,e)` | e 相对四面体外接球内外 | 同上 |
| 派生：线段相交符号、点在线/面侧、共面判定 | 由上述组合 | 同上 |
| 距离/最近点/量值类 | 浮点近似 | 相对误差 ≤ 8 ulp（单次运算链，文档给出界） |

规则：**符号函数绝不接收 epsilon**；量值函数绝不参与拓扑决策。

### 4.3 退化处理策略：两种手段，分开使用

| 场景 | 手段 | 理由 |
| --- | --- | --- |
| 组合结构（arrangement、Delaunay、三角剖分） | 符号扰动 SoS（Edelsbrunner–Mücke），按元素 id 的字典序打破平局 | 结构必须无歧义；坐标不可移动，但「谁在前」可由确定性规则决定 |
| 用户可见几何（布尔、偏移、网格） | 显式退化分类 + 规则化（regularized）输出 + 诊断报告 | 不得静默移动用户顶点；退化必须体现为「边/面被合并」或明确错误 |

SoS 的扰动深度上限固定（如 3 层），并记录到 `SolveReport.sos_triggered`，便于复现与线上定位。

### 4.4 容差契约（Tolerance Contract）

1. **谓词容差 = 0**：不存在隐式 epsilon。
2. **合并/焊接容差**（`weld(eps)`、`snap_rounding`）：必须显式传参；内部按输入包围盒对角线归一化，绝对 epsilon 只作为用户显式请求的语义。
3. **输出简化容差**（`simplify(tol)`、`offset(miter_limit)`）：显式，且写入结果报告（实际最大偏差）。
4. **点集包含的边界策略** `ContainsPolicy { closed, open, boundary_touching }`：用枚举表达语义，不用 epsilon 模拟。
5. 所有接受容差的 API 在文档中给出「容差如何相对模型尺度解释」的公式与示例。

### 4.5 一致性模型：拓扑精确 + 坐标近似

```
输入(近似坐标) ──▶ 精确符号 ──▶ 组合结构(精确、可信) ──▶ 坐标输出(double 近似)
                        ▲                                        │
                        └──── 任何拓扑决策都不得使用近似坐标 ────────┘
```

明确否决的路径：
- 先舍入到整数网格再做几何（Clipper 式）：会改变输入语义，且整数溢出/尺度依赖难以通用。
- 先算 double 交点再判符号：误差会级联成自交与裂缝。
- 用统一 epsilon 吸收近退化：在尺度差异大的模型上必然失效。

### 4.6 容忍建模（B-rep 的容差体系）

B-rep 不是「精确几何」，而是**带显式容差的近似模型**。容差不是全局 epsilon，而是绑定到实体上的精度声明：

| 字段 | 语义 | 典型初始化 |
| --- | --- | --- |
| `Vertex::tol` | 顶点到其所连边/曲线端点的最大允许偏差 | 1e-7 × 模型尺度 |
| `Edge::tol` | 边到其三维曲线/pcurve 的最大允许偏差 | ≥ 两端点 tol |
| `Face::tol` | 面到其支撑曲面的最大允许偏差（含环内裁剪曲线偏差） | ≥ 相邻边 tol |
| `Solid::tol` | 实体级精度上界，用于装配与交换 | = max(子实体 tol) |

一致性不变量（建模操作后必须校验，失败即回滚到操作前快照）：
1. 顶点到所连边的距离 ≤ `max(vertex.tol, edge.tol)`；
2. 边曲线与两侧面的 pcurve 在各自参数域上的偏差 ≤ `face.tol`；
3. 相邻面的公共边两侧容差带必须相交（可缝合）；
4. `Solid::tol ≥ max(所有子实体 tol)`；
5. 容差只能被显式操作放大，且每次放大记录来源与量值。

容差传播：布尔/求交/圆角产生的新实体，容差 = `max(输入容差, 数值误差界) + 受控余量`；增长超过输入容差 **10×** 时上报 `ToleranceGrowth` 诊断，禁止静默放大。

反模式（评审必拒）：用放大容差「修复」布尔失败、全局 epsilon 缝合、静默移动顶点。

### 4.7 曲面求交的数值基础

目标：求交结果不追求逐位精确，但必须**可认证、可缝合**。

- **区间/仿射算术**：对 patch 做包含界与符号判定，区间分离即剪枝；
- **Bézier 提取 + 凸包界**：控制点包围盒比参数域盒更紧；有理曲面在齐次坐标（4D）中取凸包再投影；
- **递归细分**：平坦性判据 = 控制点偏离平均平面 ≤ `tol_sub`；落到候选片对后再精化；
- **精化**：区间 Newton / 二分，收敛到目标容差；残差 `r = max(dist(p, S_a), dist(p, S_b))` 必须记录；
- **退化分类**：切向接触（区间无法分离但梯度秩 < 2）、重合面、边界穿越，分别走「保留接触边 / 2D 参数域布尔 / 诊断」；
- **认证输出**：每段交线输出 `{pcurve_a, pcurve_b, tol, residual}`，上层缝合只依赖这些字段，不重新猜测几何；
- **与精确后端的关系**：允许用有理区间做符号认证，但**不承诺全局精确有理交线**（ADR-015）。

### 4.8 数值失败的可观测性

```cpp
struct NumericStats {          // 由调用方选择收集（默认零开销）
  uint64_t filtered   = 0;     // 走过滤路径的谓词数
  uint64_t adaptive   = 0;     // 走自适应精确
  uint64_t exact      = 0;     // 走精确后端
  uint64_t sos        = 0;     // 触发符号扰动
  uint64_t give_up    = 0;     // 精度耗尽（应恒为 0，否则是缺陷）
};
```

- 每个算法可选返回 `SolveReport`（含 `NumericStats`、退化计数、最大残差）。
- `give_up > 0` 一律视为缺陷：转成 `Errc::numeric_failure` 并附带复现用例的最小要素。

---

## 5. 核心类型与 API 设计

### 5.1 代数空间：Point / Vector / Direction / Normal

| 类型 | 语义 | 关键约束 |
| --- | --- | --- |
| `Vector<T,D>` | 自由向量 | 可加、可缩放、可点积/叉积（D=3） |
| `Point<T,D>` | 仿射点 | `Point + Vector = Point`；`Point − Point = Vector`；**禁止 Point + Point** |
| `Direction<T,D>` | 单位方向 | 只能由 `normalize(v)` 与 `Direction::from(v)` 构造，构造后模长 = 1（误差界内） |
| `Normal<T,D>` | 单位法向 | 与 Direction 同构但语义不同（避免方向/法向混用） |
| `Frame<T,3>` | 正交标架（原点 + 三轴） | 用于局部坐标与 OBB |
| `Affine<T,3>` | 4×3 仿射（平移+线性） | 逆变换返回 `Result`（奇异矩阵显式失败） |

设计取舍：区分 `Point`/`Vector` 能静态拦截一类经典错误（点加点、法向当点用），代价是少量样板；`Direction`/`Normal` 分离仅为防语义误用，两者可 `reinterpret` 级别零成本互转（显式函数）。

### 5.2 图元与不变量

| 类型 | 表示 | sizeof（double, 64-bit） | 允许退化 | 不变量 |
| --- | --- | --- | --- | --- |
| `Point2d/3d` | 2/3 × T | 16 / 24 | — | 坐标有限（边界处校验） |
| `Box<T,D>` | lo, hi | 32 / 48 | ✔（空盒 `lo > hi` 表示空） | 构造后 `lo ≤ hi` 或明确为空 |
| `Segment<T,D>` | 2 点 | 32 / 48 | ✔（零长线段） | 无 |
| `Line<T,D>` | 点 + 方向 | 32 / 48 | ✘ | 方向非零 |
| `Ray<T,D>` | 原点 + 方向 | 32 / 48 | ✘ | 方向非零 |
| `Plane<T,3>` | 法向 + 偏移（单位法向） | 32 | ✘ | 法向单位化 |
| `Triangle<T,3>` | 3 点 | 72 | ✔（面积 0） | 无；退化由算法显式处理 |
| `Tetrahedron<T,3>` | 4 点 | 96 | ✔ | 无 |
| `AABB` 即 `Box<T,D>` | | | | |
| `Sphere<T,3>` | 球心 + 半径 | 32 | ✔(r=0) | r ≥ 0 |
| `Circle<T,2>` | 圆心 + 半径 | 24 | ✔ | r ≥ 0 |

退化图元是**合法值**，不是错误；错误只出现在「算法要求非退化」时，且必须是 `Result` 而非断言崩溃（未定义行为仅限文档明确声明的 precondition 违反）。

### 5.3 泛型参数轴

```cpp
namespace geom::v1 {

template <class T> struct scalar_traits;     // 内置 float/double/long double；自定义标量经特化接入

template <class T> concept Scalar =
    requires(T a, T b) {
        { a + b } -> std::convertible_to<T>;
        { a / b } -> std::convertible_to<T>;
        { std::isfinite(a) } -> std::convertible_to<bool>;
        typename scalar_traits<T>;
        typename std::numeric_limits<T>;
    };

template <class T, int D> struct Point;      // D = 2/3 为主；N 维算法复用 D > 3 的实例化
template <class T, int D> struct Vec;
template <class T, int D> struct Box;

// 精度策略只在算法入口注入
struct KernelFast;      // 纯 double，不启用精确回退（明确不保证退化正确性）
struct KernelRobust;    // 默认：过滤 + 自适应精确
struct KernelExact;     // 全精确（慢，用于对照与离线校验）

} // namespace geom::v1
```

三条泛型轴互不耦合：标量（`T`）→ 图元；维度（`D`）→ 图元与算法；精度策略（`K`）→ 仅算法。**图元不携带内核参数**，避免 CGAL 式类型爆炸（ADR-002）。

### 5.4 API 命名与返回语义

| 语义 | 命名 | 返回 | 说明 |
| --- | --- | --- | --- |
| 布尔判定 | `intersects(a,b)`, `contains(x,p)`, `is_degenerate(x)` | `bool` | 永不抛异常（输入已校验时） |
| 构造交 | `intersection(a,b)` | `IntersectionResult`（variant + kind 枚举） | 「无交」与「退化交」必须可区分，不能用 `optional` 糊在一起 |
| 距离 | `distance(a,b)`, `squared_distance(a,b)` | `T` | 优先 `squared_distance`，避免无谓开方 |
| 最近点 | `closest_point(a, p)` | `Point` | |
| 投影 | `project(seg, poly, mesh, p)` | `Point` / 求交结果 | |
| 包围盒 | `bounds(x)` | `Box` | |
| 变换 | `transform(x, M)`；`inverse(M)` | 值 / `Result` | 变换后自动更新退化状态 |
| 归一化 | `normalize(v)` | `optional<Direction>` | 零向量返回 nullopt，不产生 NaN |
| 精确化 | `to_exact(x)` / `to_double(x)` | 显式转换 | 禁止隐式窄化 |

API 纪律：
- 所有公开函数 `const`、`noexcept`（除非明确可能失败）；
- 返回 `Result` 的函数不写输出参数；返回大对象的函数支持调用方缓冲区重载；
- 重载族必须语义一致（同一名字在不同维度上含义相同）；
- 每个头文件自包含、可单独编译（include-what-you-use 检查）。

### 5.5 错误模型

```cpp
enum class Errc : uint8_t {
  none, degenerate, not_manifold, self_intersecting, non_finite,
  index_out_of_range, numeric_failure, io_error, unsupported, cancelled
};

struct Error {
  Errc code;
  const char* message;        // 静态字符串，零分配
  uint32_t context_a;         // 如元素 id / 行号 / 谓词编号
  uint32_t context_b;
};

template <class T> using Result = /* std::expected<T, Error>（C++23）或等价 shim */;
```

- 异常策略编译期可选：`GEOM_ERROR_MODE = expected | throw | abort`；库内部**只在入口**转换，核心路径不抛。
- 断言分两级：`GEOM_PRECONDITION`（内部逻辑不变量，debug 触发）与 `GEOM_EXPECT`（用户输入契约，debug/release 都检查热点外的边界）。
- 用户输入校验集中在 I/O、C API、pybind 边界与接受 `span` 的批处理入口（每 span 一次，向量化实现）。

### 5.6 版本化命名空间

```cpp
namespace geom { inline namespace v1 { ... } }
```

- 破坏性变更 → `v2`，旧版以 `geom::v1` 别名保留至少两个 minor；
- 废弃：`[[deprecated("use X")]]` + 迁移文档 + 在 CHANGELOG 标注移除版本；
- 实验 API 一律放 `geom::experimental`，不承诺兼容。

### 5.7 曲线与曲面类型

| 类型 | 表示 | 关键不变量 | 存储 |
| --- | --- | --- | --- |
| `Segment` / `Arc` / `Ellipse` / `Line` | 解析 | 参数域有效、半径 > 0 | 定长（≤ 64 B） |
| `NurbsCurve<T>` | 阶数 + 控制点 + 权重（有理时）+ 单调节点向量 + 定义域 | 节点非减；端点重数 ≤ p+1；权重 > 0；无零长度节点区间 | 类型 32 B 视图 + arena 中的控制点/节点 |
| `BezierCurve<T>` | 控制点 | — | 视图 |
| `Plane` | 单位法向 + 偏移 | 法向单位 | 32 B |
| `Cylinder` / `Cone` / `Sphere` / `Torus` | 轴/原点/半径/半角 | 轴单位、半径 > 0、半角 ∈ (0, π) | ≤ 64 B |
| `NurbsSurface<T>` | 双阶数 + 控制网格 + 权重 + 双节点向量 | 同曲线；允许退化边（极点）但必须显式标记 | 视图 + arena |
| `BezierPatch<T>` | 控制网格 | — | 视图 |

原则：**解析曲面永远保留类型身份**，不被泛化为 NURBS（求值与求交都更精确、更快）；NURBS 是统一的后备表示（ADR-016）。

### 5.8 B-rep 拓扑实体

| 实体 | 关键字段 | 不变量 |
| --- | --- | --- |
| `Vertex` | point, tol | tol ≥ 0；坐标有限 |
| `Edge` | curve, [t0,t1], v0, v1, tol | 端点落在 curve 上（≤ tol）；t0 < t1；无零长度参数区间 |
| `Coedge` | edge, sense, loop, pcurve, tol | 闭合实体中每条边恰有 2 个 coedge；pcurve 与 3D 曲线在 face 容差内一致 |
| `Loop` | coedge 环, face, 外/内标记 | 环闭合；每个 face 恰有一个外环；内环互不相交 |
| `Face` | surface, loops, sense, tol | 环在参数域内合法；法向与 sense 一致；面积有限 |
| `Shell` | face 集合, 开/闭 | 闭合 shell 每条边恰有 2 个 coedge |
| `Solid` | 外壳 + 内腔 shell 集合, tol | 外壳外向、内腔反向；壳之间不相交 |

存储：拓扑是**扁平数组 + 32 位代际 handle**（§6.4），不是指针图；曲线/曲面/pcurve 在 arena 中按实体索引存放（§6.8）。尺寸估算（含对齐，不含可变长几何）：Vertex 40 B、Coedge 40 B、Edge 72 B、Face 96 B、Loop 32 B、Shell 48 B、Solid 64 B。

## 6. 数据结构与内存架构

### 6.1 值语义与布局

- 图元是 **trivially copyable 的聚合体**，可 `memcpy`、可 `constexpr`（在标量支持时）；
- 热路径按值传递小对象（≤ 64 B），大对象（网格、多边形集）用视图；
- 对齐：`Point3d` 8 字节对齐；SIMD 批量视图要求 16/32 字节对齐（运行时检查，失败走标量路径）。

### 6.2 SoA 视图与批量接口

```cpp
template <class T> struct PointCloudView { std::span<const T> x, y, z; };
template <class T> struct TriangleSoupView {
  PointCloudView<T> pos;                    // 顶点位置
  std::span<const std::array<uint32_t,3>> tris;
};

// 批量查询：回调式，避免中间分配
template <class K, class F>
void bvh_query(const Bvh<K>& b, std::span<const Ray<typename K::scalar,3>> rays,
               F&& on_hit);
```

- AoS ↔ SoA 互转是显式操作（`to_soa`/`to_aos`），不在算法内部隐式转换；
- 批量 API 以「一次校验 + 向量化内核」为原则，单个 API 调用不做 N 次校验。

### 6.3 容器策略

| 需求 | 结构 | 理由 |
| --- | --- | --- |
| 多边形集合（带洞） | `PolygonSet`：CSR（`rings` 偏移数组 + 顶点数组 + `ring→polygon` 映射） | 一次分配、缓存友好、无 `vector<vector<>>` 碎片 |
| 多段线集合 | `PolylineSet`（同上 CSR） | 同上 |
| 小规模临时点集 | `SmallVector<Point,16>` | 避免布尔运算中的反复堆分配 |
| 网格 | `HalfedgeMesh` + 独立位置数组 | 拓扑与几何分离，支持只读几何的零拷贝替换 |
| 索引 | 扁平数组 + 显式空闲表（可选） | 可序列化、无指针 |

### 6.4 拓扑句柄（handle）设计

```cpp
// 32 位打包：24 位索引 + 8 位代数（防 ABA）
struct Handle {
  uint32_t packed;
  static constexpr uint32_t kIndexBits = 24;      // 单网格上限 16,777,215 个元素
  static constexpr uint8_t  kIndexMask  = 0xFFu;
  uint32_t index() const { return packed >> 8; }
  uint8_t  generation() const { return packed & 0xFFu; }
};
static_assert(sizeof(Handle) == 4);
```

- 元素删除时代数 +1；`is_valid(h)` 检出悬垂句柄；
- 溢出（超过 24 位）在插入时返回 `Errc::index_out_of_range`，绝不静默回绕；
- 句柄不暴露给 C API 之外的持久化层；序列化用「索引 + 代数」并重建。

### 6.5 Halfedge 网格布局

| 字段 | 偏移 | 类型 | 说明 |
| --- | --- | --- | --- |
| next | 0 | u32 | 同面环上的下一条半边 |
| twin | 4 | u32 | 对偶半边 |
| origin | 8 | u32 | 起点顶点 |
| face | 12 | u32 | 所属面 |
| flags | 16 | u16 | 边界/删除/属性位 |
| reserved | 18 | 6 B | 对齐填充，未来扩展（如属性句柄） |

- `sizeof(Halfedge) = 24`；100 万三角形 ≈ 300 万半边 ≈ 72 MB；
- 顶点：位置（SoA 主存储）+ `halfedge`（4 B）+ padding → 32 B/顶点；
- 面：`halfedge` + `flags` = 8 B；
- 总内存（1M 三角形）≈ 72 + 16 + 8 + 索引开销 ≈ **100 MB**，满足 §13 预算；
- 优化：叶级顶点位置可外置（只读网格用 `TriangleSoupView` 零拷贝），编辑时再物化。

### 6.6 分配器

- 所有批量临时内存走 `std::pmr::monotonic_buffer_resource`（`geom::Arena`），单个算法调用一个 arena，出作用域整体释放；
- 用户可注入 `std::pmr::memory_resource`；默认 `new_delete_resource`；
- 查询/谓词路径无分配（静态断言 + 测试挂钩统计分配次数，CI 门禁）。

### 6.7 序列化

- 二进制格式 `GEOM`：magic + 版本 + 端序标记 + 段表（`[type, offset, count, stride]`）+ 对齐填充；
- 只序列化值/索引，不序列化指针与句柄代数；
- 读取时做「长度、偏移、索引范围、有限性」全量校验（防不可信输入）；
- 可选 glTF/PLY 互转由 `io` 层完成，核心格式保持最小。

### 6.8 B-rep 存储、属性与事务

- **拓扑**：扁平数组 + 32 位代际 handle（§6.4）；删除走空闲表 + 代数递增，数组可整体迁移/序列化，无指针。
- **几何**：曲线/曲面的控制点、节点向量存放在 arena，按几何句柄索引；实体只保存「几何句柄 + 参数域」，避免拷贝。
- **pcurve**：每个 coedge 一条 2D 参数曲线；与 3D 边的参数化不要求一致，用段级映射表建立对应，缝合时按参数区间比对。
- **属性系统**：`Attributes` 为稀疏表（`(handle, type_id) → value`），支持 int/double/string/POD；**属性不参与几何运算**，仅随实体做增删改查与序列化。
- **事务**：建模操作在 `SolidEditor` 上进行（staged changes），提交时生成新 `Solid`；失败自动回滚，保证「要么有效、要么原样」。
- **序列化**：B-rep 段在 §6.7 格式上扩展（拓扑数组、几何 arena、pcurve 表、属性表）；读取时强制校验容差链（§4.6）与索引范围。

## 7. 空间索引与查询子系统

### 7.1 统一索引契约

以下以 `double`/3D 为例；实际 concept 对 `T`、`D` 泛型，且查询回调是模板参数（避免 `std::function` 间接调用）。

```cpp
template <class I>
concept SpatialIndex = requires(const I& i, Box3d b, Ray3d r, Point3d p) {
  { i.bounds() }        -> std::same_as<Box3d>;
  { i.size() }          -> std::convertible_to<size_t>;
  i.query(b, /* callback */);   // 范围
  i.query(r, /* callback */);   // 射线
  i.closest(p);                 // 最近图元
};
```

实现按「构建一次、只读并发查询」优化；动态更新用独立的 `refit`/`rebuild` 策略，不做隐式增量维护。

### 7.2 BVH（主力）

| 决策 | 选择 | 理由 |
| --- | --- | --- |
| 构建 | 分箱 SAH（16 箱，沿最长轴），O(n log n) | 质量/成本平衡；可并行分区 |
| 并行构建 | 按 Morton 序确定性分区，两阶段（分区 → 并行子树） | 结果与线程数无关（D0） |
| 节点 | 4 宽（BVH4）为默认，标量二叉为调试/对照 | 4 宽在遍历上常有 1.5–2× 收益 |
| 射线-三角形 | 水密（watertight）求交，与遍历的 slab 测试共用同一舍入语义 | 避免网格裂缝导致的漏检 |
| 查询 | 显式栈（固定 128 深度）+ 有序子节点近邻优先 | 无递归、可预测 |
| 最近邻 | 带优先队列的 best-first + 剪枝 | 精确最近，非近似 |
| 更新 | `refit()`（O(n) 自底向上）与 `rebuild()`；调用方选择 | 显式成本，避免隐式抖动 |
| 序列化 | 扁平节点数组 + 索引 | 可 mmap 只读加载 |

### 7.3 其他索引

| 索引 | 适用 | 关键参数 | 备注 |
| --- | --- | --- | --- |
| KD-tree | 点云最近邻、范围查询 | 叶大小 16–32、SAH 切分 | 3D 点云优于 BVH |
| R-tree（STR 批量装载） | 2D 多边形/矩形集合、GIS 式查询 | 节点填充率 70% | 动态插入走 R*-tree 变体（后置） |
| Uniform grid / 空间哈希 | 均匀尺度、稠密场景 | 单元格 = 平均尺寸 × 2 | 构建 O(n)，最坏退化（尺度差异）需回退 BVH |
| Broad-phase | 两集合相交对、自交检测 | 复用 BVH 双树遍历 | 输出对按 (id_a, id_b) 排序，保证确定性 |

### 7.4 复杂度与预算

| 操作 | 复杂度 | 预算（单线程，1M 三角形） |
| --- | --- | --- |
| SAH 构建 | O(n log n) | ≤ 350 ms |
| refit | O(n) | ≤ 25 ms |
| 射线查询 | O(log n) 期望 | ≥ 8 M ray/s/核 |
| 最近邻 | O(log n) 期望 | ≤ 2 µs/查询（k=1） |
| 自交 broad-phase（1M 三角） | 输出敏感 | ≤ 400 ms（无交时） |

### 7.5 面向曲面的索引与内外判定

| 需求 | 结构 | 说明 |
| --- | --- | --- |
| 面/片配对（SSI 候选） | 面级 BVH + 容差扩展盒 | 用控制凸包与曲面包围盒（含 `tol`）建树；双树遍历输出候选片对 |
| 最近点查询 | 面 BVH + 逐面 Newton | 剪枝到候选面后做参数域反求（§8.5），用残差认证 |
| 点内外判定 | 网格化 BVH 射线奇偶 + 精确符号 | 先网格化（§8.10）求射线奇偶；近边界/相切时用 winding number + 精确符号复核 |
| 干涉检查 | 双 Solid 的 BVH | 输出面/边对与最小距离，不做布尔 |

关键决策：索引只存包围盒与图元 id，不持有几何；几何变化必须显式 `rebuild`/`refit`；容差扩展是建树参数（显式传参）。

---

## 8. 算法子系统

每个算法必须以「输入契约 → 输出契约 → 鲁棒性策略 → 复杂度 → 诊断」五段式定义；以下是各子系统的架构决策。

### 8.1 凸包（2D/3D/N 维）

- 2D：Andrew 单调链，O(n log n)，共线点策略显式参数（保留/剔除/仅端点）；
- 3D：增量法 + 精确 `orient3d`，退化共面输入走「先投影到平面再做 2D」的快速路径；
- N 维：增量 + 精确 `insphere` 可选；输出为面索引（`vector<array<uint32_t,D>>`）；
- 无精确后端时，3D 凸包在近共面输入上**必须返回诊断**而非错误拓扑。

### 8.2 三角剖分

| 算法 | 输入 | 关键决策 | 鲁棒性 |
| --- | --- | --- | --- |
| 简单多边形三角剖分（含洞） | 简单多边形（可带洞） | 单调多边形分解 + 耳切；洞用桥接边合并 | 精确 `orient2d` 判凸；退化（共线）走「合并顶点」规则 |
| 2D Delaunay | 点集 | 增量插入 + 行走定位（last-face）+ SoS | 精确 `incircle`；重复点先按容差策略显式去重 |
| 约束 Delaunay（CDT） | 点集 + 约束边 | 约束插入 + 腔体重新三角化（Sloan） | 约束相交必须显式报错或先求交拆分 |
| 3D Delaunay | 点集 | 后置（M4+） | 退化（共面/共球）风险高，默认要求精确后端 |

### 8.3 2D 布尔与排列

架构选择：**基于 arrangement（DCEL）的扫描线 + 精确 winding 分类**，而非 Vatti/Greiner–Hormann 类直接裁剪。

```
输入多边形集(可自交) 
   → 边片段化(数值精确求交, 坐标近似) 
   → 扫描线建 arrangement(精确 orient 与 SoS 打破平局)
   → 每个面计算 winding number(精确符号累加)
   → 按 fill rule(non_zero / even_odd / positive) 分类保留面
   → 提取边界 → 合并共线边 → 输出 PolygonSet
```

- 支持 `union/intersection/difference/xor` 与自定义谓词（用户可表达「A 且非 B」的任意组合）；
- 自交输入默认允许（arrangement 天然处理），`allow_self_intersections=false` 时先做 O(n log n) 自交检测并报 `Errc::self_intersecting`；
- 整数模式：`snap_rounding` 到 `int64` 网格后走精确整数运算（对标 Clipper 语义），作为显式选项而非默认；
- 输出规则化：相邻共线边合并、零面积环剔除、洞归属校验；报告 `BooleanReport{input_edges, output_polygons, merged_vertices, max_residual}`。

否决：Vatti（边界情形多、难证明正确）、Greiner–Hormann（退化与洞支持差）、纯 double 扫描线（近退化必然错）。

### 8.4 2D Arrangement（DCEL）

- 半边结构，面、边、顶点三层；支持 overlay（两个 arrangement 的叠加）；
- 只读查询：面定位（walk + 随机化加速）、包含判定、遍历；
- 与布尔共用同一套扫描线与精确符号，避免两套退化逻辑。

### 8.5 曲线/曲面求值

- **求值**：NURBS 用 de Boor（O(p²)）；导数用解析公式；解析曲面走闭式；Bézier 片用 de Casteljau。求值路径零分配、标量模板化。
- **包围**：控制点为凸包的紧包围；有理情形在齐次 4D 中取包围后投影；细分后包围更紧（§4.7 用其剪枝）。
- **反求（point inversion）**：采样/网格给初值 + Newton 迭代，区间认证收敛；失败返回候选参数集而非错误点。
- **弧长/面积**：自适应 Gauss–Legendre + 误差界；按导数零点分割单调区间。
- **剪裁对应**：pcurve（2D 参数）与 surface 参数化必须显式一致；跨面比较统一在「面参数域 ↔ 3D」双射上做。

### 8.6 曲线与曲面求交（SSI）

```
SSI(S_a, S_b, tol):
  面片 BVH 配对(容差扩展) → 候选片对
  → 区间/仿射包含界剪枝（分离即丢弃）
  → 递归细分至平坦/区间可分离
  → 参数域 Newton/二分精化 → 交点 + 残差 r
  → 交线追踪（自适应步长，切向时降速）
  → 端点匹配 / 边界求交 / 拓扑拼接
  → 输出: 有序交线段 + {pcurve_a, pcurve_b, tol, r}
  失败 → 诊断（退化类型、位置、候选集）
```

| 情形 | 处理 | 输出 |
| --- | --- | --- |
| 横截（transversal） | 细分 + Newton，主路径 | 交线段 |
| 切向接触 | 区间不可分离；保留接触边/点 | 接触曲线 + 容差标注 |
| 面相重合 | 同曲面或参数重映射识别 → 2D 参数域布尔 | 面片边界 |
| 边界穿越 | 与 face 环求交，端点落在边上 | 边界交点 + 边拆分请求 |

保证：每段交线残差 ≤ `tol`、两端点一致、可被缝合消费；**不承诺精确有理交线**（ADR-015）。曲线-曲线用 3D 最近点迭代 + 区间；曲线-曲面把曲线代入曲面反求参数域。

### 8.7 B-rep 拓扑与建模算子

- **Euler 算子**（MEV/MEF/KEF…）维护欧拉-庞加莱不变量（§12.3）；**所有拓扑变更必须经受控算子**，禁止直接改数组。
- **基本体**：box/cylinder/cone/sphere/torus 的解析构造（带容差初始化）。
- **扫掠类**：extrude（方向/直线）、revolve（轴 + 角度）、loft（截面序列）、sweep（路径 + 标架传播 + 扭转）；扫掠前做自交检测（网格化粗检 + SSI 确认）。
- **修剪/分割**：交线 → 面参数域 2D 布尔（§8.3 arrangement）→ 新环 → 新 coedge/pcurve；环方向由面 sense 决定。
- **变换**：刚体、均匀缩放、镜像（镜像必须翻转 sense 并重算环方向）。
- **事务**：每个算子在 `SolidEditor` 上执行，提交前 `validate`；失败回滚并返回 `ModelingReport{new_faces, tol_growth, diagnostics}`。

### 8.8 B-rep 布尔

```
boolean(A, B, op):
  面配对(BVH + tol 扩展) → 面-面 SSI(§8.6) → 交线
  → 参数域分割面(§8.7) → 新环/coedge
  → 分类: 网格化射线奇偶 + winding/精确符号（边界模糊时）
  → 保留/丢弃面片 → 缝合（coedge 配对，容差带相交）
  → 修复(§8.12) → 校验(§12.3)
  → Solid 或 诊断
```

- **保证**：输入为有效 closed solid → 输出为有效 closed solid，且 `Solid::tol` 显式；失败必须可诊断，**绝不输出拓扑非法的 B-rep**。
- **共面重合**：走 2D 参数域布尔；**相切**：保留接触边并标注；**多壳/内腔**：逐壳分类后重组。
- **不承诺**：与商业内核相同的面片细分/拓扑；只承诺几何在容差内等价。
- 性能目标：1 万面输入 ≤ 5 s 单线程（§13.1）。

### 8.9 圆角、倒角、抽壳与偏移

| 操作 | 方法 | 失败模式（必须诊断） |
| --- | --- | --- |
| 圆角 | 盒体同族平行边（M4c-3a）、盒体全部 12 边（M4c-3c，含球面角片）与凸棱柱竖边（M4c-3b）：等半径精确圆柱/球面；一般情形 rolling-ball 近似；等/变半径；边链 | 半径超过局部曲率半径、相邻圆角干涉、尖角 |
| 倒角 | 距离/角度；与圆角共用边处理框架 | 面退化、相邻倒角冲突 |
| 抽壳 | 面偏移 + SSI + 修剪 + 封口 | 壁厚大于局部厚度、自交、封口失败 |
| 偏移 | 曲面偏移（NURBS 偏移不可精确表示 → 近似 + 误差报告）；实体偏移 | 偏移距离超过曲率半径 |

统一 blend 引擎：**边链 → 局部面片 → SSI → 缝合**；任何失败不得产生半成品，返回诊断与可回退的输入快照。

**M4c-2 已实现（范围限定）**：`chamfer_edges` 对单壳、闭、凸、全平面实体的一条或多条直边做精确倒角——每条边构造过两侧面 setback 点的平面，按精确谓词取材料侧，边链在顶点自然形成面片。`shell_solid` 接受单壳、闭、凸、全平面实体（包括斜面）与任意非空真子集 `open_faces`：闭壳内腔为各面向内偏移壁厚后的半空间与包围种子盒求交，开口面的内腔半空间沿外法向向外放松一个壁厚使凹腔穿透该面，结果统一取 `A - cavity` 的正则化差；开口结果 `cavity_shells == 0`，轴对齐闭实体保留直接内缩盒捷径。全部面开口以 `unsupported`（至少一面须闭合）拒绝；曲面或非平面、非凸、多壳或开输入壳、非 `LineCurve3` 的倒角边（全平面实体的壳边必为直线）、死或外来开口面、无可测内腔均在修改前以稳定 `Errc` + 消息拒绝且不改输入。**fillet、变半径、倒角角度、偏移与扫掠留 M4c-3**；不以多平面拟合冒充 fillet。契约见 ADR-0041，实测见 `docs/benchmarks/m4c2-shell.md`。

**M4c-3a 已实现（圆柱圆角，范围限定）**：`fillet_edges` 对轴对齐盒体的同一平行边族（1–4 条边，重复 id 合并、顺序无关）做等半径精确圆角——每条选中边生成一个精确四分之一圆柱面（`Cylinder3`），两个端盖面与四个侧面只重建一次并用 `CircleCurve3` 圆弧修剪，经 `assemble_curved_solid` 装配，仅在 `validate_topology` 干净后返回；不复用布尔运算，也不以面片逼近。体积与拓扑闭式可验：`Vol = abc - k(1-π/4)r²L`，`V=8+2k`、`E=12+3k`、`F=6+k`、`χ=2`。空选择、非有限或非正半径/容差、非盒或斜置/曲面实体、混合边族、非角边、死边、共享顶点以及 `r ≥ 半截面` 均在装配前以稳定 `Errc` + 消息拒绝且不改输入；空边集先于选项校验（空 + 默认 `{}` 返回 `unsupported`，而不是把默认半径 0 报成 `degenerate`）。顶点圆角（三边交汇）、变半径、凹边、一般凸/曲面操作数、倒角角度、偏移与扫掠留 **M4c-3c**。契约见 ADR-0042，实测见 `docs/benchmarks/m4c3-fillet.md`。

**M4c-3b 已实现（凸棱柱竖边圆角，范围限定）**：`fillet_edges` 在盒体路径之后识别单壳、闭、凸、全平面棱柱：两个端盖法向相反、共轴且环相同，截面为严格凸多边形（精确谓词，不做容差扫描；顶点数 3–64，每个端盖环顶点恰有一条竖边，侧面不沿高度拆分）；可圆角边为平行于棱柱轴的竖边。接受竖边的任意非空子集，重复 id 合并、结果与选择顺序无关，整组同一半径。每条选中竖边生成精确 `Cylinder3` 圆柱面——轴平行棱柱轴、圆心在内角平分线上、与两侧平面相切——两端由端盖平面内的 `CircleCurve3` 圆弧修剪；两个端盖环与各侧面只重建一次，经 `assemble_curved_solid` 装配，仅在 `validate_topology` 干净后返回；全程不调用布尔运算，也不以面片拟合圆柱。体积与拓扑闭式可验：`Vol = A*h - h*Σ r²(cot(θ_i/2) - (π-θ_i)/2)`（`θ_i` 为被选角内角），`V=2n+2k`、`E=3n+3k`、`F=n+2+k`、`χ=2`；64 边形全选为 `256/384/130`。半径限制是逐角的 `r*cot(θ/2)` 严格小于两条邻边长，不设全局内切圆半径上限（三角形单角 `r=0.6` 可成功，已由测试钉住）；所有角修剪后每条边还须保留 `length - left_trim - right_trim > tolerance` 的正宽度，否则拒绝而不是产生薄片面。空选择先于选项校验返回 `unsupported "fillet_edges: at least one edge is required"`；非有限/非正半径或容差、非盒非棱柱、非竖边、`r*cot(θ/2)` 超出邻边、修剪后侧面过窄、死边均在装配前以稳定 `Errc` + 消息拒绝且不改输入；装配失败以 `invalid_topology "fillet_edges: fillet could not be assembled"` / `"fillet_edges: fillet produced an invalid solid"` 防御性拒绝。实测（分支 `sdd/m4c3b`，代码提交范围 `2f5a258^..b77cd88`，Task 4 未改库源码，仅新增基准、CI 接线与文档）：Debug/Release `*prism*` 各 12 用例/103 断言（该过滤器还命中 1 个既有倒角用例，且棱柱文件有 3 个用例名不含 “prism”；文件本身新增 14 用例/132 断言），Debug/Release `*fillet*` 各 22/1,019，全量 Release 1,173 用例/683,743 断言、0 失败；全量 Debug 仍 PENDING。Release 基准 64 边形（半径 2、高 10）全 64 竖边 `r=0.05`：`11.683/14.477/15.385 ms`，体积 `125.461876478546259` 对解析值 `125.461876478546088`（相对约 `1.4e-15`）。相邻非竖边混合、球面顶点混合、变半径、非凸/多壳/曲面棱柱与一般操作数留 **M4c-3c**。契约见 ADR-0043，实测见 `docs/benchmarks/m4c3b-fillet.md`。

**M4c-3c 已实现（盒体全部 12 边倒圆与球面角片，范围限定）**：`fillet_edges` 在盒体族路径之前识别"选择恰为轴对齐盒体全部 12 条活边"的闭盒情形（按 `EdgeId` 去重后必须恰 12 条、全部存活、端点按 `max(64*tolerance, 1e-12*scale)` 匹配盒角且集合等于盒体的 12 条边；顺序无关、重复 id 合并），并直接构造 26 个曲面片、一次 `assemble_curved_solid` 装配：6 个内缩平面矩形（仍在原平面 `x_i=lo_i`/`hi_i` 上、另两坐标取 `[lo+r, hi-r]`）、12 个精确 `Cylinder3` 四分之一圆柱面（轴平行原边、位于两条内缩坐标、跨度为 `[lo_f+r, hi_f-r]`，两端由球面大圆弧修剪）与 8 个精确 `Sphere3` 球面八分片（球心在盒角内缩点、极轴取 ±e_x（`axis_direction(0)*sign[0]`，使 x 向切点成为极点）、三条边界为过球心平面的四分之一 `CircleCurve3` 大圆弧，UV 用球面图卡跨极展开且不回卷）。所有边界均为精确几何（24 条直线以一次 NURBS 折线精确表示、24 条大圆为 `CircleCurve3` 弧）；不调用布尔运算、SSI，也不以面片或采样拟合球面/圆柱。闭式可验：`V=24`、`E=48`（24 条切线与 24 条大圆弧）、`F=26`（6 平面 + 12 圆柱 + 8 球面）、`χ=2`、单壳闭；令 `A=a-2r`、`B=b-2r`、`C=c-2r`，`Vol = ABC + 2(AB+BC+CA)r + π(A+B+C)r² + 4πr³/3`。范围是轴对齐盒、恰选全部 12 边、单一半径且严格 `0 < r < 0.5*min(a,b,c)`。拒绝契约：`r ≥ 0.5*min`（含相等）返回 `unsupported "fillet_edges: radius must be less than half the smallest box dimension"`；死边（无论选择是否完整）在形状识别之后、选择诊断之前返回 `index_out_of_range "fillet_edges: edge does not belong to the solid"`；非盒仍由既有形状识别拒绝（`unsupported "fillet_edges: only a box or a convex prism is supported"`）；少于 12 条或混合选择不进入该路径，仍走既有盒族/棱柱路径的稳定诊断，绝不产出部分倒圆的实体；装配失败映射为 `invalid_topology "fillet_edges: fillet could not be assembled"`（该路径只有这一条尾部；盒族/棱柱路径还可能报各自的 `"fillet_edges: fillet produced an invalid solid"`）。近极限半径（略小于 `0.5*min`，探针到 `-1e-9`）几何上很薄但拓扑有效，仅相等被拒；该半径下 `tessellate` 会因 `2e-9` 宽的平面条报 `degenerate "tessellate: planar face triangulation failed"`（B-rep 有效且 `mass_properties` 通过），属已知限制。`mass_properties` 对球面八分片的放行由 `detail::tessellate_face_is_sphere_patch`（单环、恰三条非闭合 `CircleCurve3` 弧）收窄（`7f9df10`），不再放行任意 `Sphere3` 面。实测（分支 `sdd/m4c3c`，代码提交范围 `0b854c1..dc7c82e`，Task 4 未改库源码，仅新增基准、CI 接线与文档）：Debug/Release `rounded box*,sphere patch*` 各 11 用例/1,862 断言、0 失败，全量 Release 1,184 用例/685,605 断言、0 失败；全量 Debug 仍 PENDING（非本任务门禁，套件含已知 >20 分钟布尔用例，不以通道结果冒充全量通过）。Release 基准 100³ 盒全 12 边 `r=1`：`29.784/31.382/33.426 ms`，体积 `999743.817030359060` 对解析值 `999743.8170303602`（相对约 `1.2e-15`）。部分角选择、混合边族、变半径、非盒/凹操作数与一般 rolling-ball 混合留 **M4c-3d**。契约见 ADR-0044，实测见 `docs/benchmarks/m4c3c-rounded-box.md`。

**M4d-1 已实现（平面 profile 直线拉伸，范围限定）**：`extrude_profile(plane, profile, height, tolerance)` 把平面多边形（可带孔）沿平面法向拉伸成闭合 B-rep——两个端盖仍是"多边形 + 孔"的平面面，侧壁是每个环边一个四边形（`{b_i, b_next, t_next, t_i}`，外法向 `cross(b_next-b_i, normal)` 先按最大分量缩放再归一化），面序为底盖、顶盖、各环边四边面；不调用布尔、SSI 或任何面片拟合。输入环任意绕向：外环归一到逆时针、孔归一到顺时针（顺时针外环被接受并反向，`ring_orientation2 == 0` 的环以 `degenerate "extrude_profile: profile ring is degenerate"` 拒绝）；重复顶点（含闭合重复）以 `degenerate "extrude_profile: profile ring has a repeated vertex"` 拒绝。**简单性证书**在构造任何面之前运行：把归一化后的环拼成一个 `Polygon2d` 交给 `triangulate_polygon2`，失败即 `degenerate "extrude_profile: profile is not a simple polygon with holes"`——该管线依次做环校验、去重、去共线点、法向归一、逐孔桥接、正面积检查、耳切与"三角形面积和 = 期望面积"（`kTriangulateAreaRelTol = 1e-9`）不变式，因此孔在环外、孔嵌套、环自交都在此被拒（孔越界时桥接产生零宽缝，耳切要求严格正转向而无法吃掉它）。**证书被复用而不是重算**：证书三角化以 `AssembledFace::triangulation` 交给顶盖（原序），底盖经 `detail::extrude_reverse_triangulation` 把每个环内下标镜像（`start + size - 1 - (i - start)`）并交换三角形后两个下标得到绕 `-normal` 的逆时针绕向；装配器校验索引范围、绕向与覆盖面积（容差同上），焊接或绕向归一改变了顶点序时静默回退到重算，端盖本身仍保持多边形 + 孔。拓扑与体积闭式可验：`V=2N`、`E=3N`、`F=N+2`、`χ=2`，`Vol = (A_outer - Σ A_holes) * height`（端盖为平面，内部三角化精确，故体积精确）。拒绝契约（构造前、输入不变）：容差非有限或非正、高度非有限、高度非正、坐标非有限、环布局畸形、环绕向未定义、重复顶点、非简单 profile，均为固定 `Errc` + 固定消息；装配失败统一映射为 `invalid_topology "extrude_profile: solid could not be assembled"`，不泄漏装配器内部消息。范围限制：孔不得相切/相接（桥接需要正宽度缝，拒绝而不修复）、耳切 O(n²)（1024 边形 Release 约 300 ms）、复用提示仅作优化（结构不匹配即回退）、支撑单一实体与单一正高度；斜向/方向向量拉伸、revolve、loft、sweep 与自交修复留 **M4d-2**。实测（分支 `sdd/m4d1`，代码提交范围 `8df76cf..63e5cfe`：Task 1 `ad11c24`、Task 2 `c223ef2`+`9ab7000`、Task 3 `c536cca`、证书复用 `63e5cfe`，Task 4 与回退 pin 提交均未改库源码，仅新增基准、CI、文档与两条装配器回退测试）：Debug `*extrude*` 14 用例/99 断言，过滤通道 `*extrude*,assemble:*,*triangulate2*` 49/10461（Debug 与 Release 一致），全量 Release 1,208 用例/685,744 断言、0 失败；全量 Debug 非门禁、未运行。Release 基准（`bench/bench_m4d1.cpp`，5 次取最小/中位/最大）：1024 边形高 1 为 `286.401/297.212/322.401 ms`、体积 `314.157294036708493` 对解析值 `314.157294036709118`；512 边形 + 256 边形孔高 1 为 `126.939/143.930/152.921 ms`、体积 `235.619448841109261` 对 `235.619448841111847`；同一 profile 的证书单独三角化为 `103.813/127.637/152.904 ms`（768 三角形），说明端盖没有再被三角化。契约见 ADR-0045，实测见 `docs/benchmarks/m4d1-extrusion.md`。
**M4d-2 已实现（参数路径扫掠与两端截面放样，面片化，范围限定）**：`sweep_profile` 沿任意 `NurbsCurve` 扫掠平面 profile（可带孔），`loft_between` 在两片平行同向截面间放样。`detail::sweep_stations` 以中点弦高不超过 `facet_tolerance` 自适应二分，转向超过 45° 继续细分（深度上限 24、站数上限 65537），`detail::sweep_sections` 用双反射法传播旋转最小化标架；几何完全面片化，每对相邻站 × 每环边两个三角形，直路径比 M4d-1 棱柱多 `N` 条边与 `N` 个面（单一路径，面结构不依赖共面性）。面片按普通平面面交给 `assemble_solid`，结果是普通 `Brep`，端盖复用证书三角化（底盖经 `extrude_reverse_triangulation` 镜像）。装配前 `detail::faceted_self_intersects` 做自交证书：几何法向背离应有外向即为折返，不共享顶点且非相邻带的三角形相交为线段即判穿越（`coplanar`/`touching` 接受）；放样额外要求端截面环边方向不翻转，否则相邻带穿越落在成对测试之外。放样对应关系是逐环逐顶点下标，归一绕向保留调用方首顶点，故对应由调用方首顶点决定。拒绝契约全部在构造前：facet 容差/容差、路径、profile 有限性、环布局、环面积、重复顶点、非简单 profile、特征小于容差、折返/穿越、装配失败，各自固定 `Errc` + 消息。范围限制：面片而非理想扫掠面（体积对 facets 精确）、证书是面片级粗判、带孔端盖不参与端盖-带检测（桥接三角形会在环状 profile 上误报）、放样中不翻转环边的小扭转会被接受、开销随站数增长。实测：Debug `*sweep*,*loft*,*faceted*` 36/353，M4d-1 通道 50/10467，Release 全量 1242/685998；基准 128 边形沿 3 次样条（47 站）`853.428/920.875/940.076 ms`、体积 `65.131432`，方形放样 `0.144/0.154/0.225 ms`。契约见 ADR-0046，实测见 `docs/benchmarks/m4d2-sweep-loft.md`。

**M4d-3 已实现（NURBS 面作为实体表面，逐层打通，范围限定）**：新增 `nurbs_project_point`（阻尼 Gauss-Newton 求参数，边界处冻结被夹住的分量，9x9 网格重启兜底），`FaceUvProjection::is_nurbs` 让 NURBS 面按开参数域处理，并在收集环后强制 u 域不超过 π、环点在域内、映射非奇异；`assemble_curved_projection` 与 `assemble_curved_same_surface` 接受并按阶次/节点/控制点/权重比较 NURBS 面片；`tessellate` 以 `min(deflection, 1e-10)` 投影 uv 边界后走既有裁剪三角化；`curved_solid_volume` 按弓高自适应（上限 6 层，平坦面片单面板精确），`mass_properties` 走 `mass_add_trimmed_face`；新增 `CurvedProfile2d`（直线+圆弧截面，`curved_profile_area` 解析面积）用于构造胶囊/圆角/凹多边形棱柱夹具。拒绝契约见 ADR-0047，实测见 `docs/benchmarks/m4d3-nurbs-surface.md`。

**M4d-4 已实现（NURBS 曲线截面边界，范围限定）**：`ProfileSegment` 的 `is_nurbs`/`curve` 打通到生成器（六字段聚合初始化保持兼容）；`validate_curved_profile` 校验曲线有效性与端点一致（`1e-9*extent`），`curved_profile_area` 以自适应 Gauss-Legendre 积分 NURBS Green 项 `∫(x·y' − y·x')dt`，样条截面面积仍解析。`CurvedAssembledFace` 新增与 `arc_spans` 平行的 `curve_spans`；装配器在焊接后按到 `v0` 顶点的距离把存储曲线定向为 `v0→v1`（否则先反向访问该边的面会存入反向曲线，而 pcurve 恒按 `t0→t1` 采样、校验仍通过），共享边要求"是否有 NURBS 载荷"一致且曲线在任一方向结构相等，否则 `invalid_topology "assemble_curved_solid: shared edge curve mismatch"`；第 5 步 `editor.add_curve(CurveGeometry{curve})` 保留曲线定义域；第 6 步 pcurve 采样改为每轮二分所有超差区间（上限 `kMaxSamples = 16384`，放不下一整轮则整轮跳过），旧的从左到右插入会在紧容差下把预算耗在曲线前半段、其余留成一条长弦（泪滴端盖面积少 6.4%、棱柱体积偏 2.1%，二者已由测试隔离）。新头文件 `include/geom/brep/curved_section.hpp` 提供 `extrude_curved_profile(plane, profile, height, tolerance)`、`loft_curved_sections(start_plane, start_profile, end_plane, end_profile, tolerance)` 与 `detail::curved_section_wall_patch`：每段先规范化为定义域恰 `[0,1]` 的精确 `NurbsCurve`（直线 1 次；圆弧为每段不超过 `π/2` 的有理二次链、内权 `cos(δ/2)`、内节点倍增；NURBS 段节点仿射归一），首末控制点吸附到段端点，端盖只携带曲线载荷、底盖反向，侧壁为 `u` 沿曲线、`v` 跨两截面的张量片（`v` 为 1 次、两行同权），`u` 节点归一到 `[0,1]` 以通过 `face_uv` 的 `u ≤ π` 限制；绕向由 profile 自身 Green 项判定（顺时针走反序、`curve.reversed()`、`arc_sweep` 取反），再以 16 点/段采样经 `validate_polygon2` + `triangulate_polygon2` + `properly_cross` 做简单性证书；放样要求截面平行同向、间距为正、逐段阶次/节点/权重一致。范围限制：单一闭合 NURBS 曲线截面以 `unsupported` 拒绝，权重不同的放样拒绝而不拟合，证书是采样级而非证明，度 ≥2 的 NURBS 边的细分与质量属性尚未支持（`tessellate`/`mass_properties` 仍报 `tessellate: only line and circle edges are supported`），布尔与曲面布尔留 M4d-5；端盖为 NURBS 边，`curved_solid_volume` 是唯一闭式可验的测量路径。实测（分支 `sdd/m4d4`，代码提交 `e924880` 采样修正 + `d5dc05b` 生成器 + `8663780` 顺时针/宽节点覆盖，Task 4 仅新增基准、CI 与文档）：Debug `*nurbs profile*` 13 用例/69 断言、`*nurbs*,*curved_profile*,*volume*` 110 用例/1,540 断言，全量 Release（门禁）1,296 用例/686,369 断言、0 失败、0 跳过、退出 0（827.7 s）；Release 基准泪滴棱柱 h=3、tol `1e-7` 装配 `496.688/517.247/675.160 ms`、体积 `1,425.958/1,477.206/1,868.691 ms`，体积 `12.698388638812` 对解析值 `12.698388980385`（相对 `2.7e-8`，残差来自 pcurve 弦采样；`1e-9` 可达 `2.4e-9` 但每次约 60 s）。契约见 ADR-0048，实测见 `docs/benchmarks/m4d4-nurbs-sections.md`。

**M4d-4.5 已实现（NURBS 边细分与质量属性）**：`assemble_curved_sample_curve` 的每轮二分被抽到新头文件 `include/geom/brep/detail/nurbs_chord_sampling.hpp`（`nurbs_chord_parameters(curve, t0, t1, deflection, max_samples)`：种子为 `{t0}` + 内节点 + `{t1}`，每轮收集全部超差区间同时二分，放不下一整轮则整轮跳过，区间下限 `b-a > 1e-12`），pcurve 采样以 `max_samples = 16384` 变成薄封装、输出不变；`tessellate_sample_edge` 新增度 ≥2 的 NURBS 分支（`tessellate_nurbs_edge_supported` 只要求曲线有效且端点与顶点焊合，`max_samples = 4096`，端点取精确顶点、闭合边去掉重复末点），度 1 折线分支逐位不变、`tessellate_face_has_polyline_edge` 门禁仍只管度 1。修剪面细分暴露出"环点一 ulp 偏离矩形参数线即被当作独立零高行、长弦无论怎么细分都不收敛（预算打满 80 万三角形）"的病态，修复为 `tessellate_snap_rectilinear_ring`：在矩形门禁前把环点吸附到自身包围盒参数线（`1e-9*(1+max(|u|,|v|))`）。质量属性侧新增 `mass_snap_rectilinear_ring`，把投影环点按 `curved_sampling_deflection` 吸附到环自身包围盒的坐标线（逐轴加"包围盒跨度大于容差"守卫，避免薄环被压塌），并把端盖的存储平面法向改为指向实体外侧（底盖翻转平面 + 反向绕环，不再置 `reversed`），使平面质量积分读到正的绕环面积。实测（分支 `sdd/m4d4.5`，提交 `34817b0` 共享采样器、`b0aad1e` 装配器改道、`f2011d9` 细分分支 + 环吸附、`8d5f995` 质量属性 + 端盖法向）：Debug `nurbs chord sampling:*` 9 用例/26 断言、`*nurbs*,*tessellate*,*curved_profile*` 108/10,113、`*nurbs*,*curved_profile*,*volume*,*tessellate*,*mass*` 163/11,129，全部 0 失败；Release 基准新增细分列（deflection `1e-3`，508 三角形/256 顶点且断言水密）：装配 `497.018/553.102/663.125 ms`、体积 `1,551.503/1,687.296/2,474.992 ms`、细分 `47.436/63.193/70.134 ms`；`mass_properties` 与 `curved_solid_volume` 相对差 `1.1e-8`、形心 `z = 1.5`。任意修剪的 NURBS 面仍 `unsupported`，布尔留 M4d-5。设计与计划见 `docs/superpowers/specs/2026-12-01-m4d4.5-nurbs-edge-tessellation-design.md` 与 `docs/superpowers/plans/2026-12-01-m4d4.5-nurbs-edge-tessellation.md`。
**M4d-5a 已实现（NURBS 操作数 × 平面刀具）**：`curved_boolean_surface_gate` 不再一律拒绝 `NurbsSurface`，改由操作数级门禁 `curved_boolean_operand_is_planar` 判定——只有当另一方全部面都是平面时才放行，否则返回 `unsupported` `boolean_solid_curved: NURBS operands need a plane operand`。相交核心仍是既有 SSI：两侧面由同一批 3D 线段各自投影出 uv 切割链，新增 `curved_boolean_chain_curve` 把链在该面自己的参数网格里按 `kCutChainSubdivision = 32` 加密（弦误差因此不进入体积），再生成一条定义域 [0,1]、端点钳制到面参数矩形内的度 1 `NurbsCurve`；只在存在 NURBS 操作数时才构建曲线载荷，解析操作数保留原有的精确圆弧愈合。载荷走与圆弧愈合同构的路径：`CurvedFragment` 新增 `curve_spans`，`split_solid_heal_fragment_curves` 把与曲线重合的环段收成两个端点并挂上曲线（方向相反时存 `reversed()`，同步重排 `arc_spans`），收获时复制进 `CurvedAssembledFace::curve_spans`，反转/规范化/翻转（与 `Sphere3` 同例）都同步搬运。为让裁剪产出的片元可分类，代表点改为按三角化内切圆半径排序的候选序列，命中“点在其他实体表面”时把成员判定带宽依次收窄到 1/4、1/16；被裁剪的链端点钳回参数矩形，环闭合判定按焊接容差的 4 倍放宽（切割链只闭合到迹线误差量级）；闭合 NURBS 切割链直接拒绝（平面刀具不会产生，作为 M4d-5b 的安全网）。实测（分支 `sdd/m4d5a`，提交 `cdc7f1e` 测试、`1ac0659` 门禁、`329d2a9` 曲线载荷、`ae6b2fd` 稳健性）：Debug `nurbs boolean:*` 8 用例/62 断言、`curved boolean: torus*` 等 11/244 全绿；Release 基准 `bench_m4d5`（NURBS 三叶棱柱 × 平面盒求交，容差 `1e-5`，六面十二边）：装配 `2,869.749/3,098.937/3,447.730 ms`、体积 `1,680.507/1,787.143/1,877.014 ms`，体积 `6.349190188867` 对闭式 `6.349194490192`，相对误差 `6.8e-7`。容差扫描自 `1e-4` 起（`1e-3` 时切出的片元整片落在对方成员带内，布尔宁可拒绝也不猜），曲面刀具、NURBS×NURBS、闭合链与结果面的非矩形修剪细分仍属 M4d-5b。设计与计划见 `docs/superpowers/specs/2026-12-01-m4d5a-nurbs-plane-cuts-design.md` 与 `docs/superpowers/plans/2026-12-01-m4d5a-nurbs-plane-cuts.md`。

**M4d-5b（实现，NURBS 操作数 × 圆柱刀）：**`curved_boolean_surface_gate` 的放行表增加圆柱刀——一侧为 `NurbsSurface` 面、另一侧为 `Cylinder3` 时面片对走同一个 SSI 核心，切割链在两侧面的 chart 里各自落成同一条 degree-1 NURBS，因此装配只焊一条共享边。共享边界一致性由三处修正保证：(1) `face_uv_read_loop` 在 NURBS chart 的交界点取两次求值的规范成员（最小字典序）而不是“先到者”的参数，闭合交界同样处理，父面与碎片于是逐位一致；(2) `assemble_curved_add_pcurve` 的端点用 `1e-12` 容差重解，去掉“pcurve 停在`u = 1 - δ/2`、相邻竖线停在 `u = 1`”造成的角点薄片；(3) 平面面的面积改为“弦的鞋带 + 精确弓形面积 `r²(δ - sin δ)/2`”，与环的起点无关。`curved_solid_volume` 再把法向积分残差按参考点补回，体积因此与散度原点无关，切割恒等式 `V(diff) + V(inter) = V(prism)` 从 `1.5e-08` 降到 `2.0e-12`。

**M4d-5c（实现，NURBS 操作数 × 圆锥刀）：**`curved_boolean_operand_is_plane_cylinder_or_cone` 把圆锥刀（`Cone3`，仅整锥，裁剪过的锥片元仍单独拒绝）加入放行集，操作数消息改为 `boolean_solid_curved: NURBS operands need a plane, cylinder or cone operand`；"cone operands only support plane cutters" 门限放宽为"另一方全是平面或全是 NURBS 面"。翻转片元的收获分支把圆锥与球同例处理：保留 chart、反向曲线跨度的参数化并置 `reversed`，原先的 `flipped curved fragments are not supported yet` 拒绝不再出现。切割恒等式 `V(diff) + V(inter) = V(prism)` 为 `6.4e-06` 相对、并集恒等式 `8.1e-05`——比圆柱的 `2.1e-12` / `6.1e-11` 差，因为圆锥 chart 半径随高度增长，两个面各用自己的投影读同一条迹线，体积误差不再按共同参考点相互抵消。结果面的非矩形修剪仍被 `tessellate` / `mass_properties` 拒绝（ADR-0027 的范围限制保留），量测走 `curved_solid_volume`；容差窗口为 `{1e-5}`（`1e-4` 时迹线样本跨切面焊不上，三种运算都以 `result touches itself along an edge` 拒绝）。实测（分支 `sdd/m4d5b`，提交 `f5252db` 门禁与测试、`18811eb` 驱动注释）：`nurbs cone boolean:*` 5 用例/45 断言全绿；基准圆锥行装配 `6,007.396/6,297.400/6,643.367 ms`、体积 `2,660.670/2,717.404/3,240.489 ms`，体积 `0.755687321595`（棱柱 `12.698388980385`、整锥 `0.821002880138`）。诊断结论：H1（SSI）被否定，拒绝都发生在 SSI 之前的门禁与收获层。设计与计划见 `docs/superpowers/specs/2026-12-05-m4d5c-curved-cutter-completion-design.md` 与 `docs/superpowers/plans/2026-12-05-m4d5c-cone-cutters.md`。

**M4d-5d（结论，锥切残差）：**两条锥 lane 恒等式维持在 `1e-5` 关闭。诊断否定了 trace 密度与读取容差假说（迹线 22→80,958 点、读取容差 `{1e-5,1e-6,1e-7}` 都动不了 `6.387e-06`，强制平面 `tolerance/8` 亦然），把 `8.11e-05` 定位到锥从不触及的平面端盖：两个体对同一操作数面持有两套多边形（交点体 1,748 点 vs 差集体 444 点），弓高面积偏差不抵消。同时定位 `curved_boolean_chain_curve` 把开放段闭合成一条弦的 bug（已验证后回退，随 mesher 里程碑落地）。修剪曲面 mesher 按设计 D2 推迟到自有里程碑——通用修剪路径在锥切泪滴壁上耗尽细化预算与 2M 三角形上限；`1e-4` 窗口的 `edge is used once` 判定为非流形 trace（`weld` 6.4e-3 远大于迹线弦高 `2.5e-05`），窗口保持 `{1e-5}`。计划见 `docs/superpowers/plans/2026-12-06-m4d5d-cone-cut-residuals.md`。

**M4d-5e（实现，pcurve 采用）：**`CurvedAssembledFace` 新增与 `curve_spans` 平行的 `pcurve_spans`，布尔驱动用 `face_uv_coedge_run` 读回操作数 coedge 的存储 pcurve，按边几何（接受反向 span 曲线）与段角点匹配，装配第 6 步逐点照抄（焊点校验 `max(8*tolerance, 1e-12)` 失败才退回采样）；反转、规范化与翻面（含平面重投影）都搬运它。根因是装配在 `weld = max(64*tolerance, 1e-9*scale)` 上收敛，与操作数创建容差不一致。锥 lane 两条恒等式由 `6.3873e-06 / 6.35465e-06` 收紧到 `1e-9` 并保留，辅以跨体逐点 pcurve 相等测试（盖 731/1025、壁 257/263、锥切链 673 点）。全量 Release `1,330 例 / 688,177 断言，0 失败`。契约见 ADR-0048 `### Pcurve sharing`，计划见 `docs/superpowers/plans/2026-12-06-m4d5e-pcurve-consistency.md`。



### 8.10 网格化（tessellation）

B-rep 与网格世界的**唯一契约**（ADR-017）：

| 契约项 | 要求 |
| --- | --- |
| 水密 | 相邻面共享边的采样点逐点相同；闭合实体无边界边 |
| 偏差 | 弦高 ≤ 用户容差；角度偏差 ≤ 用户角度容差 |
| 无翻转 | 所有三角形法向与面 sense 一致；无零面积 |
| 覆盖 | 面参数域被完整三角化；内环挖空正确 |
| 可复现 | 同输入同参数 → 同网格（D0） |

```
tessellate(Solid, deflection):
  边采样（所有边，容差驱动）→ 面参数域 CDT(§8.2，边界点复用)
  → 3D 抬高 + 中点/曲率偏差估计 → 超差则细分 → 焊接 → 定向
```

输出 `TriangleSoup`（共享顶点）或直接 `HalfedgeMesh`；开壳/多壳/退化边（极点）显式处理。目标吞吐 ≥ 1M 三角形/s 单线程（中等复杂度曲面）。

### 8.11 质量属性

- 体积/面积/质心/惯性矩：散度定理 + 裁剪面 Gauss–Legendre 积分，误差界显式给出；
- 与网格化结果交叉验证（容差内一致），不一致则报 `Errc::numeric_failure`；
- 零面积/零体积面贡献为 0，但计入诊断计数。
- M2 实现：平面面用边界采样后的多边形精确矩，解析曲面面用全场 Gauss–Legendre
  （仅未裁剪整矩形，其余返回 `unsupported`）；QA-11 以解析闭式替代 OCCT 参考
  （ADR-0022，实测最大相对误差 7.62e-10，见 `docs/benchmarks/m2.md`）。

### 8.12 修复与缝合（heal）

- **缝隙桥接**：找容差带相交的 coedge 对，合并顶点或插入桥接边，记录 `gap` 量值；
- **容差重分配**：显式、单调、有上限；禁止「放大到能过」；
- **小边/小面移除**：折叠 + 局部重拟合，标记 `lossy` 并给误差上界；
- **重拟合曲面**：近似（最小二乘 NURBS），误差上界写入报告；
- **拒绝策略**：`gap > 阈值` 或修复会破坏 Euler 不变量时，返回诊断而非静默修改。

### 8.13 网格处理

| 能力 | 算法 | 关键约束 |
| --- | --- | --- |
| Halfedge 构建 | 索引三角网 → 半边，O(n) | 非流形边（>2 面）与边界必须显式区分；构建失败返回 `not_manifold` 并给位置 |
| 网格校验 | 流形性、定向一致、水密性、欧拉特征、自交 | 作为公共工具，所有布尔/简化输出前强制执行 |
| 简化 | QEM（二次误差度量）+ 边界/法向约束 | 保持流形与特征边；误差报告实际 Hausdorff 上界 |
| 重网格 | 各向同性（Botsch–Kobbelt 式分裂/坍缩/翻转/松弛） | 目标边长按尺度归一化；禁止翻转 |
| 平滑 | Laplacian / Taubin | 体积损失可量化 |
| 定向 | 基于有向体积符号的连通分量翻转 | 多分量分别定向 |

### 8.14 网格布尔（网格侧最高风险项）

```
A, B (closed 2-manifold 三角网)
  → 显式焊接/吸附(可选, 记录被合并顶点数)
  → 双 BVH 候选对(精确包围盒剪枝)
  → 精确符号的三角形-三角形相交(交点坐标近似, 拓扑关系精确)
  → 共面重叠: 投影到平面做 2D 精确布尔, 结果回投
  → 交点注册 → 边细分 → 重三角化(局部约束 Delaunay, 保形)
  → 区域分类: 射线奇偶 + 精确符号(或 winding number)
  → 保留/丢弃 → 缝合 → 一致性修复(去重、合并共线、闭合边界)
  → 不变量校验: manifold / watertight / orientation / 无自交
```

保证声明（写入文档与测试）：
- 输入为 **closed 2-manifold 且无自交** → 输出为 closed 2-manifold，拓扑一致；坐标误差 ≤ 输入尺度 × 1e-12；
- 输入不满足条件 → 返回 `Result` 诊断（含失败元素 id），**绝不输出「看起来像但拓扑非法」的网格**；
- 不承诺与商业内核的数值级一致（这是浮点几何的本质限制）。

### 8.15 SDF / Marching Cubes / 体素化

- 窄带 SDF：BVH 最近距离 + 符号（winding number 或射线奇偶，精确符号）；
- Marching Cubes 用标准表 + 顶点焊接；等值面在网格边界处需外扩 1 层；
- 体素化（表面/实体）：保守面片法 + 内部填充，输出可逆（误差报告）。

### 8.16 其他查询级算法

最近点对、Minkowski 和（2D 凸多边形）、线段/三角形相交、点集直径（旋转卡壳 2D）、多边形面积/周长/质心（精确求和：Kahan/补偿求和）。均要求「结果 + 误差报告」。

---

## 9. 并发与执行模型

### 9.1 线程安全契约

| 对象 | 契约 |
| --- | --- |
| 只读索引/网格/多边形集 | 多线程并发读安全（无内部可变缓存） |
| 只读 B-rep `Solid` | 并发读安全；建模算子不修改输入，返回新 `Solid`（事务语义，§6.8） |
| 算法调用 | 无全局可变状态；所有临时内存来自调用方 arena 或线程局部 |
| 用户回调 | 由调用方保证线程安全；库不串行化回调 |
| 数值环境 | 库不修改舍入模式/FP 环境标志 |

### 9.2 执行策略

```cpp
struct Serial {};
struct Parallel { unsigned threads; size_t grain; };
template <class Exec, class F>
void parallel_for(Exec, size_t n, size_t grain, F&& f);
```

- 默认串行；并行必须显式传入执行策略，不做「偷偷开线程」；
- 并行分区基于确定性划分（Morton/索引区间），确保 D0 算法与线程数无关；
- B-rep：面配对与 SSI 可按面并行，**拼接/修复/校验串行**（D1）；输出顺序按面 id 归一化；
- 取消：`CancelToken` 可选传入长算法（B-rep 布尔、网格布尔、重网格、网格化），在检查点轮询。

### 9.3 确定性等级

| 等级 | 含义 | 适用 |
| --- | --- | --- |
| D0 | 逐位一致（跨平台/跨线程数） | 谓词、索引构建、凸包、Delaunay 结构 |
| D1 | 拓扑一致，坐标允许 ulp 级差异 | 并行浮点归约、部分网格算法 |
| D2 | 仅几何等价（容差内） | 迭代式几何优化（重网格、平滑） |

每个算法头文件显式标注等级，测试按等级选取断言方式。

---

## 10. 扩展机制与互操作

### 10.1 concepts 扩展点

| 扩展点 | concept | 用户可替换 | 示例 |
| --- | --- | --- | --- |
| 标量 | `Scalar` | ✔（内置 float/double/long double 经 traits；自定义标量特化 `scalar_traits`） | 嵌入式用 `float` 省内存 |
| 精确后端 | `ExactReal` | ✔（有理数/大浮点） | 离线高精度校验 |
| 空间索引 | `SpatialIndex` | ✔ | 用户已有加速结构接入查询算法 |
| 分配器 | `std::pmr::memory_resource` | ✔ | 游戏引擎 arena |
| 属性系统 | `Attributes` | ✔（自定义 `type_id` + POD） | 材质、颜色、工艺标签 |
| I/O | `MeshReader`/`MeshWriter` | ✔ | 私有格式 |

### 10.2 互操作

- **Eigen**：`Eigen::Map` 零拷贝互转（`adapters/eigen.hpp`，仅显式 include）；
- **Python**：pybind11 + `buffer protocol` 零拷贝接 NumPy；批量接口一次跨界；
- **C API**：不透明句柄（网格/多边形/`Solid`）+ `geom_status` 返回码 + 显式释放函数；唯一承诺 ABI 稳定；
- **STEP/IGES**：内核**不内置**解析（§1.3）；由适配器或应用层转换为 B-rep API，预留 `BrepImporter` 概念；
- **WASM**：`-fno-exceptions` 变体 + 单线程执行策略；
- **序列化**：见 §6.7/§6.8；glTF 仅作为可选 I/O，不进入核心依赖。

---

## 11. 构建、依赖与打包

### 11.1 CMake 目标

| target | 类型 | 内容 | 依赖 |
| --- | --- | --- | --- |
| `geom::core` | INTERFACE | L0–L2 全部头文件 | 无 |
| `geom::brep` | STATIC | L5 B-rep 内核（SSI / 布尔 / 圆角 / 网格化 / 质量属性 / healing） | core, index, cgeom |
| `geom::algo` | STATIC/SHARED | L5 网格算法（网格布尔 / SDF / 体素化 / 偏移） | core, index, cgeom |
| `geom::io` | STATIC | L6 I/O（含输出前网格/多边形校验） | core, cgeom |
| `geom::capi` | SHARED | C ABI | brep, algo, io |
| `geom::tests` / `geom::bench` / `geom::fuzz` | 内部 | 测试基础设施 | 全部 |

### 11.2 编译选项矩阵

| 项 | 默认 | 说明 |
| --- | --- | --- |
| C++ 标准 | C++20 | concepts/ranges/`std::span`；C++23 `expected` 可用时自动启用 |
| 浮点 | `-O2`；**禁止 `-ffast-math`**；`-ffp-contract=off`（谓词 TU） | 误开 fast-math 会破坏误差界，CI 用编译检查拦截 |
| 异常 | 开（可关） | `GEOM_NO_EXCEPTIONS` 时错误仅走 `Result`/abort |
| RTTI | 关（默认） | 无运行时类型识别需求 |
| 并行 | 关（默认） | 可选 TBB/自建线程池后端 |
| 精确后端 | 关（默认） | 可选 GMP/MPFR/boost::multiprecision |
| 警告 | `-Wall -Wextra -Wconversion`（/W4） | 库自身零警告 |

### 11.3 依赖策略

| 依赖 | 角色 | 强制 | 隔离方式 |
| --- | --- | --- | --- |
| C++ 标准库 | 基础 | 是 | — |
| GMP / MPFR | 精确数域 | 否 | `GEOM_USE_GMP` + `numeric/exact_gmp.hpp` |
| TBB / 线程池 | 并行 | 否 | `GEOM_USE_TBB` + 执行策略适配 |
| Eigen | 互操作 | 否 | 仅 `adapters/eigen.hpp` |
| zlib/zstd | 压缩序列化 | 否 | 仅 `io` 层可选 |
| CGAL / Manifold / Clipper2 / OCCT | **测试期差分参考** | 否 | 仅 `tests/oracle/`，不进入安装产物 |

### 11.4 分发

- CMake 安装导出：`geomConfig.cmake` + `geomTargets.cmake` + `pkg-config`；
- vcpkg / Conan 配方；`FetchContent` 支持；
- 语义化版本；`CHANGELOG.md` 记录 API/行为变更；
- CI 矩阵：{MSVC 19.3x, GCC 12+, Clang 15+} × {Windows, Linux, macOS} × {Debug, Release, RelWithDebInfo} × {exceptions on/off} × {sanitizers}。

---

## 12. 质量保障体系

测试策略的完整定义（覆盖目标、测试设计方法、工具链、缺陷流程、反模式）见 **[testing-strategy.md](../quality/testing-strategy.md)**；本章只固化架构级约束。

### 12.1 测试分层与覆盖门槛

| 层级 | 内容 | 运行时机 | 时间预算 |
| --- | --- | --- | --- |
| L1 单元 | 单函数/单类型：等价类、边界、错误路径 | 每次提交 | < 30 s |
| L2 组件 | 模块内组合（如 hull + Delaunay 计数一致） | 每次提交 | < 60 s |
| L3 性质/变形/差分 | 随机性质、变换不变性、与 oracle 对比 | PR（快速档）/ 夜间（全量） | 5 min / 1 h |
| L4 系统/集成 | C API、序列化往返、语言绑定 | PR | < 10 min |
| L5 非功能 | 性能、TSan、fuzz、变异 | 夜间 / 每周 | 按任务 |

| 门槛 | core / numeric / primitives / curves / surfaces | cgeom / index | brep（M2+） |
| --- | --- | --- | --- |
| 行覆盖 | ≥ 95% | ≥ 90% | ≥ 85% |
| 分支覆盖 | ≥ 85% | ≥ 70% | ≥ 80% |
| diff 覆盖（本 PR 改动） | 100% | 100% | 100% |
| 变异分数 | ≥ 80% | ≥ 70% | ≥ 60% |

规则：
- diff 覆盖 100% 为硬门禁；未覆盖分支必须标注 `// GEOM_COVERAGE_EXEMPT: <理由>` 并评审；
- 每个 `Errc` 至少一个触发用例；每条公开 API 至少有正例、边界、失败路径三类用例；
- 谓词的过滤路径与精确路径都必须被测试执行（计数器证明，而非口头声明）；
- 覆盖率以 Linux + GCC + gcovr 结果为准，避免工具链差异；Windows 不做覆盖率统计。
- 分支覆盖按 gcov 语义计数（每个 `&&`/`||` 操作数与防御守卫各算一个分支）；M1b 实测
  全局 77.6%、cgeom 73.1%，门禁据此校准为全局 75%、core 85%、cgeom 70%（详见
  `docs/quality/testing-strategy.md` §2）。

### 12.2 测试五件套

| 类型 | 工具 | 覆盖目标 | 判据 |
| --- | --- | --- | --- |
| 单元测试 | doctest（低编译成本） | 每个公开函数 + 每个失败路径 | 覆盖门槛见 §12.1；断言精确符号/精确值，禁止 `>= 0` 式弱断言 |
| 性质测试 | rapidcheck（固定种子） | 代数律、不变量、守恒量 | 随机 10k 例无违反；失败打印种子与最小输入 |
| 变形测试 | 自研 generator | 平移/旋转/缩放/输入置换/细分不变性 | 几何结果在容差内一致；1e-200…1e200 尺度不改变符号 |
| 差分测试 | 整数 oracle + CGAL / Manifold / Clipper2 / OCCT（仅测试） | 谓词 1e6 例；小规模（n ≤ 200）几何对比；B-rep 对 OCCT | 符号 100% 一致；拓扑同构 + Hausdorff ≤ 阈值；体积/面积一致 |
| 模糊测试 | libFuzzer（结构感知 mutator） | 解析器与算法入口 | 夜间 1 h；里程碑出口要求 24 h 无崩溃/超时/UB |

### 12.3 不变量校验器（公共工具）

| 模块 | 不变量 |
| --- | --- |
| 多边形集 | 环闭合、无自交（可选）、洞在壳内、绕序一致、面积 ≥ 0 |
| 三角网 | 索引合法、无退化面、定向一致、流形性、水密性、欧拉特征 |
| arrangement | 每条边恰有两个面/边界、面绕序与 winding 一致 |
| BVH | 节点包围盒包含子节点、叶节点与图元一一对应、无空内部节点 |
| 布尔输出 | 输入并集/差集的面积（体积）守恒在容差内 |
| B-rep 拓扑 | 欧拉-庞加莱 `V − E + F − (L − F) = 2(S − H)`；每条边恰 2 个 coedge；外环唯一；壳定向一致；无悬垂 handle |
| B-rep 容差链 | 顶点/边/面容差满足 §4.6 的 5 条不变量；`Solid::tol` ≥ 子实体最大容差 |
| pcurve | 每条 coedge 的 pcurve 与 3D 边在 face 容差内逐点一致（采样校验） |
| 网格化 | 水密（无边界边）、无翻转、弦高/角度偏差 ≤ 参数、共享边采样逐点一致 |
| SSI 输出 | 每段残差 ≤ tol；段间端点一致；交线位于两曲面上（采样校验） |

每个校验器自身必须有负向测试：喂入故意损坏的结构，断言返回具体 `Errc` 而非崩溃或静默通过。

### 12.4 退化语料库

- `tests/corpus/degenerate/`：共线、重合边、共面、重复点、零面积、反向绕序、近退化（1 ulp 级扰动）、超大尺度比（1e9:1），每类 ≥ 20 例；
- `tests/corpus/cad/`：相切接触、重合面、共边、退化边（极点）、细长面、容差链装配、多壳/内腔、自交输入，每类 ≥ 20 例；
- 每个模糊测试崩溃都固化为语料 + 单测；语料带 `.sha256` 与来源说明，删除需评审；
- 语料序列化格式与 §6.7 一致，便于跨平台复现。

### 12.5 静态检查与质量门禁

- clang-tidy（bugprone/performance/modernize 子集，`-Werror`）；
- include 依赖检查（§3.3 矩阵）；
- ABI 检查：仅对 `geom::capi` 使用 abi-compliance-checker；
- 分配计数测试：查询路径 0 分配；
- 覆盖率门禁：CI 运行 gcovr，模块阈值见 §12.1，未达标阻塞合并；
- 变异测试：每周夜间，核心模块分数低于门槛时生成缺口清单并在下一迭代清零；
- 并发：TSan 夜间任务覆盖只读索引/网格的并发查询与线程数扫描；
- 确定性检查：D0 算法在多平台输出哈希一致（Windows/Linux/macOS × MSVC/GCC/Clang）；
- 模糊测试：夜间 1 h，里程碑出口要求 24 h 无崩溃；
- 性能门禁：金标准基准回归 > 5% 阻塞合并（见 §13）。

### 12.6 里程碑测试出口

| 里程碑 | 测试出口（与 testing-strategy §14 一致） |
| --- | --- |
| M0 | 谓词整数 oracle 1e6 通过；退化枚举全过；core/numeric 覆盖达标；跨平台符号哈希一致 |
| M1 | Delaunay 空圆性质 1e3 用例；BVH 差分 1e5 射线；覆盖达标；夜间 fuzz 24 h 无崩溃 |
| M2 | B-rep 不变量负向用例齐全；网格化水密率 100%；OCCT 差分（M2 偏差：改用解析闭式解，OCCT 仍为长期参考，见 ADR-0022） |
| M3 | 网格布尔体积守恒；SSI 语料通过率 100%（失败可诊断）；接入 OSS-Fuzz |
| M4 | 性能预算达标；变异分数达标；三平台矩阵全绿 |

---

## 13. 性能工程

### 13.1 初始预算（待 M1 基线校准，校准后作为 CI 门禁）

| 指标 | 目标值 | 条件 |
| --- | --- | --- |
| `sign_orient2d` 过滤路径 | ≤ 2.5 ns/call | x86-64, -O2, 无 AVX 特化 |
| `sign_orient3d` 过滤路径 | ≤ 5 ns/call | 同上 |
| 1M 点 2D Delaunay | ≤ 1.2 s 单线程；≤ 250 ms（16 线程） | 均匀分布 |
| 1M 三角形 BVH 构建 | ≤ 350 ms 单线程 | SAH 分箱 |
| 射线查询吞吐 | ≥ 8 M ray/s/核 | 网格 1M 三角 |
| 10 万顶点多边形并 | ≤ 80 ms 单线程 | 含 arrangement + 分类 |
| NURBS 曲面求值（p=q=3） | ≤ 80 ns/call | 单 patch，双精度 |
| B-rep 网格化吞吐 | ≥ 1M tri/s 单线程 | 中等复杂度曲面 |
| SSI 单对面（横截） | ≤ 100 µs | 细分深度 ≤ 12 |
| 1 万面 B-rep 布尔 | ≤ 5 s 单线程 | 单一操作，含修复与校验 |
| 质量属性（1 万面） | ≤ 50 ms | 体积/质心/惯性矩 |
| 1M 三角网格内存（halfedge） | ≤ 120 MB | 含位置与拓扑 |
| 单模块头文件编译 | ≤ 0.5 s/TU | MSVC/GCC/Clang 取最差 |
| 聚合头编译 | ≤ 2 s/TU | 同上 |
| 静态库体积 | ≤ 8 MB | Release，无调试信息，仅 double 实例化 |

### 13.2 热点路径设计检查表（PR 评审强制）

- [ ] 无堆分配（析构函数/RAII 也不得分配）
- [ ] 无虚函数、无 `std::function`、无 `shared_ptr` 拷贝
- [ ] 无异常抛出；错误以返回值表达
- [ ] 无 `pow`/`sqrt` 滥用（优先平方距离/比较）
- [ ] 无隐式 `double`↔`float` 转换（`-Wconversion` 把关）
- [ ] 分支可预测性：退化判定前置，热路径分支少而稳定
- [ ] 数据布局：热字段相邻、避免 false sharing（并行分区按 64 B 对齐）
- [ ] 不修改全局 FP 环境

### 13.3 方法

- Google Benchmark + 固定随机种子 + 统计显著性（中位数 + 置信区间）；
- 性能门禁：3 个金标准基准回归 > 5% 阻塞合并；
- SIMD：`geom::simd` 最小封装（SSE2/AVX2/NEON）+ 标量 oracle 对拍（逐元素语义一致，非逐位）；
- 谓词保持标量（分支多），批量查询/包含测试可 4/8 宽向量化；
- 定期做「无过滤 vs 过滤」对比，防止过滤层本身成为开销。

---

## 14. 版本、兼容性与治理

| 项 | 策略 |
| --- | --- |
| 版本 | SemVer；`MAJOR` = 破坏性 API；`MINOR` = 兼容新增；`PATCH` = 修复 |
| API 兼容 | 源码兼容优先；破坏性变更走 `v2` 命名空间 + 保留期 ≥ 2 个 minor |
| ABI | 仅 `geom::capi` 承诺稳定；C++ 侧不承诺（显式文档化） |
| 废弃 | `[[deprecated]]` + CHANGELOG + 迁移指南；至少一个 minor 后才移除 |
| 实验 API | `geom::experimental`，无兼容承诺 |
| 决策记录 | `docs/adr/NNNN-title.md`，一页纸：背景/选项/决策/后果 |
| 评审 | API 变更需 RFC + 两名维护者批准；架构变更需更新本文档并版本+1 |

---

## 15. 风险登记册

| # | 风险 | 影响 | 概率 | 缓解 | 触发信号 |
| --- | --- | --- | --- | --- | --- |
| R1 | 布尔运算（B-rep 与网格）在退化输入上不可靠 | 高（核心卖点受损） | 高 | 严格不变量校验 + 可诊断失败 + 语料库持续扩充；必要时限制输入契约 | 差分测试失败率 > 0.1% |
| R2 | 精确算术性能悬崖（Tier D 比例升高） | 中 | 中 | 监控 `NumericStats.exact` 比例；优化过滤层；分级降级策略 | 精确率 > 0.1% |
| R3 | 模板/头文件导致的编译期爆炸 | 中 | 中 | 显式实例化、类型擦除门面、分层头文件、`extern template` | 聚合头 > 2 s |
| R4 | API 膨胀与命名不一致 | 中 | 中 | API 评审清单 + 面向任务的能力矩阵 + 删除非必要重载 | 公开符号数季度增长 > 20% |
| R5 | 用户误用容差导致「看起来对」的结果 | 中 | 高 | 显式容差 + 尺度归一化 + 报告实际偏差 + 文档示例 | 用户反馈「结果偏移」 |
| R6 | 平台浮点差异（FMA 收缩、x87、FTZ） | 高 | 中 | 编译选项矩阵 + 双误差界 + 跨平台确定性测试 | 哈希不一致 |
| R7 | 并行引入非确定性 | 中 | 中 | 确定性分区 + D0/D1 分级 + 线程数扫描测试 | 同输入不同结果 |
| R8 | 参考实现许可污染 | 高 | 低 | 仅测试期依赖、独立 `tests/oracle` 目标、产物扫描 | 产物含 GPL 符号 |
| R9 | 性能回归悄悄累积 | 中 | 高 | 基准 CI 门禁 + 仪表盘 + 季度性能审计 | 5% 回归告警 |
| R10 | 范围蔓延（特征树 / STEP / 装配约束） | 高 | 中 | §1.3 非目标 + 里程碑出口条件 + 架构评审 | 需求池出现参数化历史/装配求解 |
| R11 | SSI 在切向/重合输入上失败率超预期 | 高 | 高 | 退化分类 + CAD 语料库 + 诊断回退；必要时限制契约（要求横截相交） | SSI 诊断率 > 1% |
| R12 | 容差链不一致导致缝合失败或模型漂移 | 高 | 中 | 容差传播规则（§4.6）+ 每步校验 + 增长上限告警 | `tol_growth > 10×` |
| R13 | 圆角/抽壳失败率高，用户信任下降 | 中 | 高 | 明确失败模式 + 诊断 + 不做半成品 | 失败率 > 5% |
| R14 | 高精度算术在 SSI 上性能悬崖 | 中 | 中 | 区间过滤 + 仅认证阶段升精度 + 按面并行 | 单对面 > 1 ms |

---

## 16. 演进路线（架构演进，非项目排期）

### 16.1 能力矩阵（"全面"的可验收边界）

| 能力域 | 具体能力 | 落地里程碑 |
| --- | --- | --- |
| 谓词与图元 | 2D/3D 精确谓词、全套图元、仿射变换、包围盒 | M0 |
| 曲线曲面 | 解析曲面、NURBS/Bézier 求值/导数/反求/包围、弧长 | M0 |
| 2D 计算几何 | 凸包、Delaunay、CDT、简单多边形三角剖分、布尔、arrangement | M1 |
| 空间索引 | BVH/KD/R-tree、射线、最近邻、broad-phase 相交对、自交检测 | M1 |
| B-rep 基础 | 拓扑、Euler 算子、基本体、网格化、质量属性、不变量校验器 | M2 |
| 曲面求交 | SSI（横截/切向/重合/边界）、曲线-曲线、曲线-曲面 | M3 |
| B-rep 布尔 | 面配对、面分割、分类、缝合、修复、容差模型 | M3 |
| 高级建模 | 圆角/倒角/抽壳/偏移、扫掠类、healing | M4 |
| 网格算法 | 网格处理、网格布尔、SDF/Marching Cubes、体素化 | M4 |
| 互操作 | STL/OBJ/PLY/glTF、C API、pybind11、Eigen、WASM | M5 |
| 首版明确不做 | 参数化特征树、STEP/IGES 解析、装配约束求解、GPU 加速 | — |

### 16.2 里程碑

| 里程碑 | 内容 | 出口条件（必须全部满足） |
| --- | --- | --- |
| M0 地基 | L0/L1/L2、谓词、曲线曲面求值、Build/CI、测试骨架、语料库雏形 | 谓词与 CGAL 符号 100% 一致（1e6 随机 + 退化集）；NURBS 求值/导数对解析解校验通过；编译矩阵全绿；依赖检查生效 |
| M1 计算几何与索引 | hull、Delaunay、CDT、多边形三角剖分、多边形布尔、KD/BVH 完整（拆分为 M1a/M1b，见 §16.3） | QA-1/QA-2/QA-4 达标；性质与差分测试通过；性能预算校准并入库 |
| M2 B-rep 基础 | 拓扑、Euler 算子、基本体、网格化、质量属性、B-rep 校验器 | QA-11 通过；QA-10 FAIL（性能，见 §16.3）；网格化水密率 100%；欧拉-庞加莱校验全绿；容差链校验生效；M2 范围限制：单壳实体、angle_tolerance 预留、§8.11 网格交叉校验延后 |
| M3 求交与布尔 | SSI、面分割、B-rep 布尔、容差模型、healing 初版 | QA-8/QA-9/QA-12 达标；R11/R12 缓解措施验证；失败全部可诊断 |
| M4 高级建模与网格 | 圆角/倒角/抽壳/偏移、扫掠类、healing 完整、网格处理/网格布尔/SDF/体素化 | QA-5 达标；R13 失败率 ≤ 5% 且全部带诊断；网格与 B-rep 双侧回归通过 |
| M5 产品化 | I/O、C API、pybind、Eigen、WASM、性能打磨、1.0 | QA-3/QA-6/QA-7 达标；C ABI 检查通过；文档与示例完备 |

依赖关系：M1 依赖 M0 的谓词、曲线曲面与测试设施；M2 依赖 M1 的 arrangement/CDT/索引；M3 强依赖 M2 的拓扑、网格化与容差模型；M4 在 M3 之上；M5 依赖前五者的 API 稳定。

### 16.3 M0/M1/M2/M3a/M3b-1/M3b-2/M3b-3/M3c-1/M3c-2、M3c-3a、M3c-3b、M3c-3c-1、M3c-3c-2a、M3c-3c-2b、M3c-3c-4a、M3c-3c-4b1、M3c-3c-4b2、M3c-3c-4b3a、M3c-3c-4b3c-1 与 M3c-3c-4b3c-2 出口状态（2026-11-22）

**M0 地基：已满足。** 谓词以独立整数/Fraction oracle 对拍（1e6 随机 + 共线、1 ulp、
抵消、1e±200、次正规语料），NURBS 求值与导数对解析解校验，三平台 CI 矩阵已配置；
`orient2d` 过滤路径实测约 48–76 ns/call（不同批次；预算 200 ns），见
`docs/benchmarks/m1.md`。

**M1 按两段验收，避免把未实现项算作达标：**

- **M1a（代码与测试完成；覆盖率已实测）**：`hull2d`、`delaunay2`（一般位置
  前置）、`Bvh`（raycast/nearest）及其性质与暴力差分测试；安装包与 consumer 工程
  验证。对应实施计划 T11–T14。CI `coverage` job（Release 覆盖率构建）实测：全局
  行 96.6%、分支 77.6%；core 模块分支 86.7%、行覆盖 ≥95%。按 §12.1 校准后的门禁
  通过。
- **M1b（代码与测试完成；验收未达成）**：`cdt2`、`triangulate2`、
  `arrangement2`/`boolean2`、KD 树与 BVH 的代码及性质/差分测试已完成；QA-2
  一致性测试与 `geom_bench_m1b` 已入库（实现取舍见 ADR-020）。**验收状态
  （2026-11-08 实测，见 `docs/benchmarks/m1b.md`）**：QA-1 FAIL，仅为性能——
  winding 播种修复后面积相对误差 1.78e-13（门禁 1e-12）已通过；拆分阶段优化后
  并集 1.08 s（较 4.8–4.9 s 降低约 4.5×），仍超 80 ms 门禁约 13×；QA-4 FAIL
  （构建 1.5 s vs 350 ms，0.35 Mray/s vs 8）；QA-2 的 `tsan` job 已在
  ubuntu-24.04 CI 通过；覆盖率实测 cgeom 分支
  73.1%（门禁 70），行 ≥90。因此 **M1b 代码质量门禁通过，但 QA-1/QA-4 性能验收
  未达成**，不得据 §16.2 的 M1 行声称已达标。

**M2（代码与测试完成；QA-11 达标、QA-10 未达标）**：B-rep 拓扑、MEV/KEV 欧拉
算子、box/cylinder/cone/sphere/torus 基本体、平面与解析曲面网格化、质量属性、
拓扑与容差校验器均已实现（实现取舍见 ADR-0021、ADR-0022）。M2 只支持单壳
实体（不建模壳朝向，多壳/腔体与布尔一起延后到 M3）；`angle_tolerance` 只校验、
不参与采样；§8.11 的网格交叉校验与 OCCT 差分 oracle 延后，QA-11 使用解析
闭式解。Debug 与 Release 各 405 个用例、451,098 条断言全绿（ctest 47.2 s /
8.5 s）。CI `coverage` job 实测：全局行 95.9%、分支 81.2%；core 98.4%/92.8%；
cgeom+index 95.8%/84.0%（gcovr 已排除编译器生成的异常/不可达分支），均高于
§12.1 门禁。**验收状态
（2026-11-08 实测，见 `docs/benchmarks/m2.md`）**：QA-11 PASS，最大相对误差
7.62e-10（门禁 1e-6），质量属性在局部参考系累加、1e3–1e6 平移回归通过；QA-10
FAIL，16,666 个盒体 / 99,996 面 / 199,992 三角形，
吞吐 0.20 Mtri/s（门禁 1.0 Mtri/s），水密与朝外卷绕检查通过；网格化只覆盖
平面与解析曲面，曲面质量属性只接受未裁剪整矩形。因此 **M2 代码与正确性门禁
通过，但 QA-10 性能验收未达成**，不得据 §16.2 的 M2 行声称已达标。

**M3a（平面布尔：代码与测试完成；QA-8 未达标）**：`plane_frame`、`face_query`、
`face_intersect`、`inside`、`planar_cut`、`assemble`、`boolean_solid`、多壳/
腔体校验、诊断与 QA-8 基准均已实现（实现取舍见 ADR-0023）。M3a 只支持平面面：
曲面面返回 `unsupported`；pcurve 为直线 2D 线段；整面重合接触可成功，只有触及
宿主面环边的部分共面补丁诊断为 `not_closed`；装配按实体角判定腔体归属并组装
外壳/腔体壳，`validate_topology`（测试会调用，调用方也可用；`boolean_solid` 自身
不校验结果）另做保守的 AABB 预检加点/接触探测，不做精确壳-壳求交；边相接触
的 L 形对称差诊断为 `invalid_topology`（已记录，不做 T 型缝合）。操作数必须是
单实体、单壳；多实体与多壳输入均返回 `unsupported`，但结果可为多壳（外壳 +
腔体），也可为多实体（不相交并集，体积相加）。Debug 与 Release 各 516 个
用例、455,084 条断言全绿；`/W4 /WX /utf-8` 下零警告；新增头文件均可独立编译。
**验收状态（2026-11-10 实测，见 `docs/benchmarks/m3a.md`）**：QA-8 FAIL，两个
5002 面棱柱（共 10,004 面）的并、交、差分别耗时 636,040 ms、550,446 ms、
559,297 ms（门禁 5,000 ms，超出 110–127 倍）；体积恒等式相对误差 5.93e-14 /
5.93e-14 / 5.88e-14（门禁 1e-9，正确性通过、性能未通过）。机器：i7-8550U、15.9 GB、
Windows 10 19045、MSVC 19.44、Release。因此 **M3a 功能范围已达成，QA-8 性能
验收未达成**；不得据 §16.2 的 M3 行声称 M3 里程碑已完全达成。

**M3b-1（SSI：代码与测试完成；QA-9 语料通过、基准未达标）**：`ssi()` 与
`detail/ssi_surface.hpp`、`ssi_patch.hpp`、`ssi_tri_tri.hpp`、`ssi_solver.hpp` 已实现
（实现取舍见 ADR-0024）：自适应细分 + AABB 宽相 + 三角-三角种子 + 四参数 Newton +
3D 分量聚类 + 周期缝感知闭合。输入是未修剪的参数补丁；横截相交输出有序折线且每段
`residual ≤ tolerance`；相切、重合、退化补丁与不收敛返回 `SsiIssue` 诊断码，不静默
返回空集（无段但三角对报告过接触时返回 `no_convergence`）；段预算耗尽返回 `numeric_failure`；追踪在参数域边界停止，精确边界求交与边拆分留给 M3b-2；`max_depth` 下限为
6，容差下限为 `2·eps·max(1,max|corner|)`，`rejected_segments` 是
`max(0, extracted - accepted)` 的饱和差。QA-9 语料 200/200 例（球-平面极点相切、
不同写法/尺度的重合平面、同轴等半径圆柱、圆环-平面相切）全部被诊断（100
`tangent_contact` + 100 `coincident`），无无效输出；
Debug 与 Release 各 673 个用例、549,443 条断言全绿，`/W4 /WX /utf-8` 下零警告。
**验收状态（2026-11-11 实测，见 `docs/benchmarks/m3b-ssi.md`）**：QA-9 基准 FAIL，
单位球-平面 1000 次横截调用中位数 15.91 ms/对（min 9.39 ms、max 24.48 ms），目标
100 µs/对，约 159 倍；正确性通过（1000 次调用各 1 条曲线，共 31,000 段，最大残差
6.44e-10，门禁 1e-9）。M3b-2 见下一段；M3b-3（healing）见再下一段；QA-8 仍是 M3a 的
性能 FAIL，不因本任务改变。因此
**M3b-1 的 SSI 功能与 QA-9 语料达成，QA-9 性能验收未达成**；不得据 §16.2 的
M3 行声称 M3 里程碑已完全达成。

**M3b-2（曲面布尔：代码与测试完成；QA 语料 12/12、基准 PASS）**：
`boolean_solid_curved` 及其 `split_face_curved`、`assemble_curved_solid`、
`split_solid_by_plane` 的曲面切分与 `detail/curved_volume.hpp` 已实现（实现取舍见
ADR-0025）。范围是解析曲面：操作数面只允许 `Plane3`/`Cylinder3`；球、圆环、锥
在入口返回 `unsupported`（前两者延后到 M3c，锥因侧面环穿过顶点延后），NURBS
面同样返回 `unsupported`。SSI 交线在面 uv 域切面：周期缝片段重新 wrap 进
`[u₀, u₀+2π]` 并在 `u = 0`/`u = 2π` 两条缝边上精确落点，闭合一整圈的交线旋转到
缝上；端点接合容差为 `max(64·tolerance, 1e-5·uv 对角线)`，共享角点由两条端段
直线的交点重建（`2·junction_tol` 的 uv 位移上界），落在圆弧边界上的端点径向
投影回精确圆点，圆弧台阶阈值 0.5 rad 区分圆弧段与边界弦。片段按正则化成员
关系保留/丢弃，单连通装配；共面接触、相切接触、翻转曲面片段、多连通结果与
边相接触结果全部映射为带稳定消息的 `unsupported`。分类网格优先用 `tessellate`
的网格（完整基本体），修剪操作数回退到 uv 三角化 + 容差焊接 + 边界共形扇 +
闭合校验，回退网格不闭合时返回 `numeric_failure`。修剪后的曲面面仍不能
`tessellate`/`mass_properties`（体积走 `detail::curved_solid_volume` 的参数域积分），
修剪网格化与质量属性留给 M3c。Debug 与 Release 各 797 个用例、623,289 条断言
全绿，`/W4 /WX /utf-8` 零警告。**验收状态（2026-11-12 实测，见
`docs/benchmarks/m3b2-curved-boolean.md`）**：QA 语料 12/12 通过——六个正例
（偏移帽盒并/交/差、缝上盒并、x ≥ 0.5 平板交、贯穿帽盒交）体积相对误差 ≤ 1e-6
且 `validate_topology` 干净，六个反例（球、圆环、锥、NURBS、相切、共面）全部是
带稳定消息的 `unsupported`，每例两次运行结果一致；基准 PASS，圆柱-盒体并/交/差
中位数 156.9 / 156.3 / 152.2 ms（目标 2000 ms/操作；分类网格为默认 1e-3 弦高，
整圆 71 段，142 顶点/280 三角形）。因此 **M3b-2 的功能与性能门禁均达成**；
M3b-3（healing）见下一段，QA-8/QA-9 的既有 FAIL 不因本任务改变。

**M3b-3（healing 初版：代码、测试与 QA-12 证据完成）**：`heal_brep` 与
`detail::heal_plan`/weld 辅助函数已实现（实现取舍见 ADR-0026）：只处理目标
实体的平面面与直线边，先测量全部边界边候选，再以 `max_gap` 作为 §8.12 的
“容差带相交”判据；只有双方都首选彼此的互近邻边才缝合，竞争配对报
`ambiguous_gap`，方向不一致报 `inconsistent_orientation`，不静默猜测。焊点
容差取 `max(keep.tol, drop.tol, gap)`，边/面/实体按 §4.6 单调提升，并由
`raise_tolerances(max_tolerance)` 统一封顶；`max_tolerance` 预检查覆盖“输入链
已高于 cap”的情况，任何超限都拒绝。所有修改在 `SolidEditor` staged 副本上
完成，`commit()` 校验失败、壳仍未闭合或 Euler 特征变化时返回原输入，绝不发布
部分缝合结果；pcurve 为所有与焊后存活顶点相邻的边重建。**验收状态
（2026-11-13 实测，见 `docs/benchmarks/m3b3-healing.md`）**：QA-12 正例
1e-6 缝隙裂盒闭合成通过 `validate_topology` 的实体，4 个唯一焊点、4 条缝合边，
`max_closed_gap=1e-6`、`max_tolerance=1e-6`，体积 1（误差 1.11e-16，门禁
1e-9）；1e-3 缝隙被拒绝，`gap=0.001`、位置 `(0,0,0.5005)`，输入指纹不变；
对已闭合结果再次 heal 为幂等。Debug 与 Release 各 859 个用例、623,976 条断言
全绿，`/W4 /WX /utf-8` 零警告。M3b-3 只交付初始焊接 + 缝合 + 容差提升；
小边/小面移除、曲面重拟合、多实体缝合与曲面缝隙桥接仍留给 M4，容差逐次
provenance 也延后（ADR-0026 记录了该 §4.6 偏差）。

**M3c-1（修剪圆柱面网格化 + 修剪质量属性：代码、测试与 QA-13 证据完成）**：
`tessellate()` 对曲面包尔产生的修剪解析面走 uv 环路径——
`trimmed_face_boundaries`（`geom` 公开 API，`include/geom/brep/trimmed_domain.hpp`）
用相邻面共享的边采样索引建环（不重采样），
`triangulate_trimmed_domain` 在 uv 中三角化，直边域按条带分解并把每条裁剪壁
的采样扇出回边界，因此粗/细裁剪壁都与平面邻居逐位焊接；细化是**逐边自适应
弦高**（`0.9*deflection`，预算 `8*triangles+64`，总三角形 2,000,000 上限），
不是逐面统一细分。质量属性用同一份 uv 三角化，按 7 点 Dunavant 在精确曲面上
积分（步长 `max(sqrt(8*curved_sampling_deflection), 5e-2 rad)`，默认
`curved_sampling_deflection = 1e-5`）；整面解析面保持原矩形 Gauss-Legendre
路径，MSVC x64 上输出逐位不变（其他标准库按解析值 1e-8 校验）。**验收状态（2026-11-13 实测，见
`docs/benchmarks/m3c1.md`）**：QA-13 通过——60 度开窗圆柱（8 面/57 边/51
顶点）在 `deflection = 2e-3` 下水密、有限、逐面分组，两次运行逐字节一致；
1e-2/2e-3/1e-3/1e-4 的三角形数为 468/894/1268/3744，侧面 uv 面积和
`11.519173063163` 对环面积 `11.519173063162574`，最大弦高偏差 `0.009314`、
内向 0；质量属性 r=1 体积相对误差 `4.4e-10`、r=10 缩放面 `4.4e-11`（步长
下限只限制内部求积密度与运行时间，不限制体积精度）。Debug 与 Release 各 893 个用例、657,831 条
断言全绿，`/W4 /WX /utf-8` 零警告。**限制**：孔洞（窗口不跨缝合线时产生外环
+ 孔）与斜切椭圆边界当时返回 `Errc::unsupported`；直线段孔环、且采样环 unwrap 后严格位于一个周期片内的孔洞自 M3c-3c-4a 起已支持，孔环非直线段或孔洞跨过或触及周期切仍拒绝（ADR-0033），斜切椭圆边界仍不支持；球/圆环/锥操作数、度 >= 2 的
NURBS 修剪轮廓、布尔留下的 190 个同面 `7e-13` 擦边点（`1e-12` 绝对容差下 0
个 T 型接缝）都记录为 M3c-2/布尔精度范围（ADR-0027）。

**M3c-2（圆环操作数：支持；球/锥：明确不支持）**：`boolean_solid_curved` 现在
接受 `Torus3` 操作数，`Sphere3`/`Cone3` 仍在入口返回 `unsupported`（取舍见
ADR-0028，实测见 `docs/benchmarks/m3c2.md`）。

圆环面是单条缝合线环围成的闭曲面，uv 环面积为零；M3c-2 先对 seam-only 面合成
解析参数矩形（环为 `[0, 2π]²`），在合成域上跑既有 arrangement，再剥掉落在合成
矩形边上的链（`trim_face_chain_on_domain_side`，容差
`max(64·tol, 1e-6·2π)`）；闭链按 3D 端点恒等闭合，因此合成边不进入任何
`CurvedFragment::loops`。切链只接受**经过缝合线的闭环**：开放链返回
`"split_face_curved: open cuts on a seam-only face"`，不接触缝合线的内部闭环
返回 `"closed cut crosses the seam twice"`。环的 `v` 图卡从 `(-π, π]` 包装进
`[0, 2π]` 并在该轴缝合线处切分（`trim_face_window_polyline`），跨
`v = 0/2π` 的切链不会留下 `2π` 跳变。

环面切平面受限制：必须垂直于环轴（归一化后 `|n·axis|` 在 8 ulp 内为 1）或
包含环轴（`|n·axis|` 在 8 ulp 内为 0，且 `|n·center − offset| <= tolerance`），
否则在配对前返回 `unsupported`
`"boolean_solid_curved: torus cut plane must be perpendicular to or contain the torus axis"`。
`make_torus` 只把轴保存在 `kAnalyticSurfaceUnitTolerance = 1e-12` 的单位长容差内，
所以两处入口都先归一化轴再比较；近轴/近垂直平面不做几何吸附并保持拒绝；倾斜平面自 M3c-3c-4b3c-1 起只在整环面（单壳、单环、无洞）对全平面操作数、且平面与轴既非垂直也非含轴（`|n·axis|` 距 0 与 1 都大于 `1e-3`）时由图表重定原点支持，缝穿越超过两处、无自由 v 带、相切或非整环面仍拒绝（见下面 4b3c-1 段与 ADR-0037）。环面交线按 SSI 折线切分（弦逼近），残差由
`CurvedBooleanReport::max_cut_residual` 报告，QA-14 要求 `<= 1e-3`；平面帽上的
切圆仍解析愈合（垂直轴两圆 `R ± sqrt(r² − d²)`、含轴两个管截面圆），因此 QA-14
三条行的体积都到 `1e-6` 相对。

**球面缺口**：零面积缝合环的裁剪、极点绕行的 cap 环、`split_solid_heal_fragment`
把绕行经线折进切割弧跨度、`球 ∩ 球` 两条缝接触的跨链接合。消息为
`"boolean_solid_curved: sphere operands need cap topology; booleans are deferred to M3c-3"`，
`CurvedBooleanReport::face_pairs == 0`。

**锥面缺口**：垂直轴、顶点下方的平面给出不接触缝合线的内部闭环（判
`"closed cut crosses the seam twice"`）；含轴平面给出终止在底圆的开放经线链
（判 open cuts），且需要顶点焊接与顶点扇形体积；`curved_solid_volume(cone)` 当时
在顶点投影处失败。 (superseded by M3c-3c-4b1/4b2; see ADR-0034, ADR-0035)消息为
`"boolean_solid_curved: cone operands need closed-cut and apex topology; booleans are deferred to M3c-3"`，
`face_pairs == fragments == kept == 0`。

**QA-14**（`tests/unit/curved_boolean_qa14_test.cpp`）三行：`torus ∩ z ≥ 0` 与
`torus ∩ x ≥ 0`（跨 v 缝）体积各 `2.4674011002723395`，`torus ⊂ 盒` 体积
`4.934802200544679`、`cuts == 0`；两次运行体积逐位相同。Debug 与 Release 各
933 个用例、659,233 条断言全绿，`/W4 /WX /utf-8` 零警告。

待 M3c-3：布尔结果的一般修剪网格化、偏移平行/倾斜环切、内部闭环与开放切链、
锥顶点与球 cap、NURBS 操作数、精确 torus/cone 愈合。

**M3c-3a（球面闭合纬度环：支持；M3c-3 未完成）**：`boolean_solid_curved` 现在
接受 `Sphere3` 操作数，支持闭合且经过缝合线一点的纬度环切链；球帽、帽补集与
两纬度环之间的 band 三类结果通过 QA-15（取舍见 ADR-0029，实测见
`docs/benchmarks/m3c3a.md`）。合成参数矩形经
`CurvedBooleanFaceInfo::synthetic_domain` 暴露给驱动，
`curved_boolean_region_loops` 用矩形代替零面积缝合环做成员判定，
`curved_boolean_clip_pair` 在矩形上裁剪并在边界交点共享精确 3D 顶点；触及极点的
cap 片段把极点行折成恰好一个 `v = ±π/2` 的 uv 点；无极点且恰有两个环的 band 片段
在 `u = 0` 缝合列把两条纬度环拼成一个环。内部闭环、跨缝合线两次的闭环与开放切链
仍在 arrangement 之前拒绝（开放切链 `"open cuts on a seam-only face"`、闭环未触缝
`"closed cut does not reach the seam"`、跨缝两次 `"closed cut crosses the seam twice"`、
切链落在参数域边界 `"cut lies on the parameter domain boundary"`）。
QA-15 三行体积 `0.6544984694978736` / `3.534291735288517` / `3.9542179533184135`，
每行跑两次，`validate_topology` 干净、单壳、相对误差 `<= 1e-6`、第二次体积逐位
相同；cap/complement 分类网格闭合，slab 的 band 轮廓无法三角化（`"a face outline
could not be triangulated"`），该行改用每条边恰被两个 coedge 使用的结构判据。
Debug 与 Release 各 940 个用例、659,153 条断言全绿，`/W4 /WX /utf-8` 零警告。
球/球 lens 已在 M3c-3b 关闭（见下）；锥操作数、偏移/倾斜 torus 切平面、一般修剪网格化与
NURBS 仍待 M3c-3c；本行只关闭 M3c-3a，不得据此声称 M3c-3 完成。

**M3c-3b（球/球透镜：支持；M3c-3 未完成）**：`boolean_solid_curved` 现在接受两个
整球操作数，前提是球心连线在 8 ulp 内与某坐标轴对齐、两球相交。非整球或部分球报
`"boolean_solid_curved: sphere/sphere booleans need whole-sphere operands"`；包含、
外切、内切、分离报 `"...need two crossing spheres"`；斜置报
`"...placement is not axis-aligned; general placements are deferred to M3c-3c"`。
整球对在驱动内被重画到共享图卡（`axis = ±n`、共享 `x_axis`，
`curved_boolean_rechart_whole_spheres`），使球/球精确交圆成为两张图卡的纬度，lens
的两个球面 cap 走 M3c-3a 的闭合纬度环切分与装配；重画只改图卡朝向，圆心、半径、
容差与报告语义不变，递归深度 2（一次重画 + 一次不动点），不设递归计数器。
QA-16（`tests/unit/brep_boolean_curved_test.cpp`）四行：交 `11π/96`、并 `245π/96`、
差 `39π/32`，以及不等半径 + 非零原点 + 中心线沿 `+x` 的通用行（参考值由 cap 公式
给出 `0.476624485444623`）；每行 2 面、1 壳、`validate_topology` 干净、
`shell_is_closed_by_uses` 通过、恰一条被两个 coedge 反向使用的 rim 边、两次运行
chart 体积逐位相同。lens rim 在 `1e-9` 下约 4098 点，`curved_solid_volume` 在
ear clipping 上不收敛，因此 QA-16 度量 chart cap 体积，并在 3a cap 语料上交叉校验
helper 一次（库 `0.6544984694978736`、`1e-6`；helper 差 `<= 1e-12`）。基准
`geom_bench_m3c3b`（Release，20 次/操作）布尔中位数 `421.0` / `416.4` / `421.3` ms、
chart 体积 `5.34` / `3.56` / `3.70` ms，实测见 `docs/benchmarks/m3c3b.md`、取舍见
ADR-0030。Debug 与 Release 各 949 个用例、659,600 条断言全绿，
`/W4 /WX /utf-8` 零警告。一般位置球/球、包含/相切/分离、锥操作数、一般修剪网格化
与 NURBS 仍待 M3c-3c；本行只关闭 M3c-3b，不得据此声称 M3c-3 完成。

**M3c-3c-1（一般位置球/球：支持；M3c-3 未完成）**：`boolean_solid_curved` 的球/球重画不再要求中心线轴对齐——`axis` 直接取中心线单位向量（`boolean_solid_curved.hpp:1807`），8 ulp 比较（`kAxisAgreement`，`boolean_solid_curved.hpp:1809-1813`）只是重画后的不动点终止判据，不是放置门。整球判定与相交判定不变：非整球/部分球报 `"...need whole-sphere operands"`，包含、外切、内切、分离报 `"...need two crossing spheres"`。缝端点落在参数域内几个 ulp 时，`trim_face_split_seam_only` 用 `1e-12 * max(1, |u_lo|, |u_hi|)` 把它吸附到域侧，并重算 min/max 再做域检查（`trim_face.hpp:988-1015`）；整球缝环改由相对面积 `|area| <= 1e-12 * extent^2` 识别（`trim_face.hpp:1517`），斜置图卡缝环的舍入面积（实测 `6.16e-33`）不再把它误送进常规裁剪。没有 rim snapping：Task 3 实测两片 cap 的 rim 本就相同，投影到交圆的补丁是惰性的，未进入生产代码。QA-17（`tests/unit/curved_boolean_qa17_test.cpp`，37° 放置、`d = 1.5`）断言交集体积 `11π/96`（`1e-6` 相对）、恰 1 个 shell、恰好 2 个面（两片 cap）、单条被两个 coedge 反向使用的共享 rim、`validate_topology` 干净、同参数两次 chart 体积逐位相同，共 17 条断言；Debug 与 Release 各 952 个用例、660,068 条断言全绿，`/W4 /WX /utf-8` 零警告。15° 已知难例是独立用例（既有 off-axis 用例，2 次布尔、21 条断言，现复用 `check_one_shared_rim`），分列于 33 次旋转语料之外；后者由 30° 全圈 12 次、0°/45°/90° 并/差 6 次、10° 细网格 10 次与 5 个固定种子随机抽样组成（429 条断言），均通过。实测见 `docs/benchmarks/m3c3c.md`，取舍见 ADR-0031。包含/相切/分离、非整球操作数、锥、torus、NURBS 与布尔结果修剪面网格化仍未支持；本行只关闭 M3c-3c-1，不得据此声称 M3c-3 完成。

**M3c-3c-2a（合成参数域分割器基础设施：部分；torus 偏移切面延后）**：新增 `trim_domain.hpp`（`TrimFaceDomain`、`TrimSideKind`、`trim_face_domain`、`trim_face_window_polyline/chains`）与 arrangement 型 `trim_face_split_domain`；`split_face_curved` 对球面合成参数域改由该分割器处理，带存储内环的合成面在分割前返回 `unsupported "split_face_curved: stored holes are not supported yet"`，不再静默丢洞；twisted 缝交叉返回 `unsupported "...twisted seam crossings are deferred to M3c-3c-4"`，嵌套/混合封闭切割返回 `numeric_failure "...nested closed cuts are not supported"`，等大小岛重叠返回 `numeric_failure "...fragments do not partition the chart"`。torus 保持 M3c-2 的平面切契约与守卫；偏移/倾斜平面需要周期 v 带的两 rim 契约与装配 rim 配对，实测 v 原点平移与全宽 v 侧环两种做法均未通过偏移验收、并使 5 个居中平面 torus 布尔回归，故延后 M3c-3c-2b，受阻工作树保存为 `.superpowers/sdd/m3c3c2a-splitter/task-3-blocked.patch`。QA-18a（`tests/unit/curved_boolean_qa18_test.cpp`）断言整球双纬线经公共分派得到 3 个单环片段、每片非空、两次运行环数一致；Debug 与 Release 各 975 个用例、660,201 条断言全绿，`/W4 /WX /utf-8` 零警告。取舍见 ADR-0032，本里程碑无新增基准（`docs/benchmarks/m3c3c2a.md`）。当时偏移/倾斜 torus、twisted 交叉、多环洞、布尔结果修剪网格化与 NURBS 仍未支持（偏移平面随后由 M3c-3c-2b 关闭）；本行只关闭 M3c-3c-2a 的收窄范围，不得据此声称 M3c-3c-2 或 M3c-3 完成。

**M3c-3c-2b（水平偏移 torus 平面：支持；M3c-3 未完成）**：`split_face_curved` 对 `Torus3` 整图卡面经 `trim_face_domain` 分派到 `trim_face_split_domain`；球面保留历史 seam-only 包装，行为逐字节不变。周期 v 带现在恰有一条整周环：`(0,v0)` 沿下 rim `+u` 到 `(2π,v0)`，沿右缝列 `+v` 到 `(2π,v1)`，沿上 rim `-u` 回 `(0,v1)`，再沿左缝列 `-v` 收于 `(0,v0+δ)` 的同一缝副本；环为 CCW，面积 `2π(v1-v0)`，不再产生两条零面积 rim，也不再产生全宽缝环。公开入口对偏移 torus 带的结果与直接调用 `trim_face_split_domain` 逐环一致。水平偏移平面（法向沿 torus 轴，`z=c` 任意偏移）在交/并/差三种操作中被接受：R=1、r=0.5 原点 torus 与盒 `{-2,-2,0.25}..{2,2,2}`、容差 `1e-9` 实测交 `2/24/23`、`0.9647593052603948`，并 `9/122/116`、`31.970042895284287`，差 `3/110/108`、`3.970042895284284`，均单壳、`validate_topology` 干净、第二次交集体积逐位相同。倾斜平面与轴平行偏移平面仍由 `boolean_solid_curved: torus cut plane must be perpendicular to or contain the torus axis` 拒绝且 `report.face_pairs == 0`；存储内环、twisted u 缝交叉、参数域边界切、内部岛、带切割或存储内环的修剪 torus 面以既有精确消息拒绝（无切割无洞的修剪面按原样返回）。trimmed periodic-v 面网格化仍不支持（`tessellate: torus face is missing a seam`、`tessellate: trimmed band wall is not closed`），本里程碑不声称网格化支持。Task 4 只新增拒绝测试与文档；计 983 用例、660,301 条断言（Debug 与 Release 相同），`/W4 /WX /utf-8` 零警告。取舍见 ADR-0032，实测见 `docs/benchmarks/m3c3c2b.md`。多环洞、锥顶、一般 twisted 交叉与 trimmed periodic-v 网格化仍待 M3c-3c-4；本行只关闭 M3c-3c-2b 的水平偏移与整周环范围，不得据此声称 M3c-3c-2 或 M3c-3 完成。

**M3c-3c-4a（修剪曲面的直线段孔洞：支持；M3c-3c-4 未完成）**：`tessellate_trimmed_strip_triangles_impl`（`tessellate.hpp:1101`）的条带分解现在接受 `rings = {外环, 孔环...}`：每个环的采样同时进入行层与列，偶奇穿越规则本来就能让一条带在孔洞两侧产生多个内部区间，孔洞因此无需新的三角化器；孔采样沿用孔环已有的焊接位置。周期外环仍按人工切分成两片，每个孔按「所有采样严格位于某一片边界内」分配到该片；孔采样落在人工切上、或孔不严格属于单片时返回 `unsupported "tessellate: trimmed curved face hole crosses the periodic cut"`（`tessellate.hpp:1836`），孔的行层同时插入两片的缝壁与切壁，避免 T 型接缝。非直线段孔环在三角化前返回 `unsupported "tessellate: trimmed curved face hole boundary is not rectilinear"`（`tessellate.hpp:1747`）。质量属性侧 `mass_add_trimmed_face` 删除单边界门，逐环要求直线段后把外环与全部孔一次交给 `triangulate_trimmed_domain`；非直线段边界返回 `unsupported "mass_properties: trimmed curved face boundary is not rectilinear"`（`mass_properties.hpp:447`）。QA-20（`tests/unit/tessellate_trimmed_test.cpp`）在同一用例里对开窗圆柱先以 `{1e-3,0.35}` 网格化并做水密检查、再以 `{1e-9,24,1e-5}` 求质量，体积落在 `1e-6` 相对门内；实测细网格 1236 三角形/620 顶点/0 边界边/0 非流形边、侧面 uv 面积 `11.519173063162778`（解析 `4π-π/3 = 11.519173063162574`）、体积 `5.8238533084266857`（在 `[5.8200,5.8266]` 内），粗网格 `{1e-2,0.35}` 452 三角形/228 顶点、体积 `5.8001219438259604`（低于验收区间，如实记录），质量体积 `5.8265738271299785` 对解析 `5.826573829717787` 相对 `4.44e-10`（门 `1e-9`）。斜切边界仍以既有消息拒绝；跨人工切的窗口（盒 `{-2,-0.5,0.5}..{-0.5,0.5,1.5}`）网格化按 `"hole crosses the periodic cut"` 拒绝，质量侧因不做周期分片仍可积分（`5.8265738271295096`，同一解析体积），这是 M3c-3c-4a 的已知不对称。非直线段孔洞暂无可构造夹具（垂直圆柱切割先在上游布尔返回 `boolean_solid_curved: flipped curved fragments are not supported yet`），仅由预检查代码固定。Debug 与 Release 各 986 用例、668,843 条断言全绿，`/W4 /WX /utf-8` 零警告。取舍见 ADR-0033，实测见 `docs/benchmarks/m3c3c4a.md`。存储内环合成面、twisted 缝交叉、NURBS 孔与 trimmed periodic-v 网格化仍不支持；本行只关闭 M3c-3c-4a 的直线段非跨切孔洞范围，不得据此声称 M3c-3c-4 或 M3c-3 完成。

**M3c-3c-4b1（锥面图卡、顶点投影与终点落在域侧的开放切链：支持；M3c-3 未完成）**：`face_uv_project_cone`（`face_uv.hpp:140`）现在接受距顶点相对舍入带 `1e-9*max(1,v_apex)` 内的点，返回 `{previous_u 或 0, v_apex}`，`previous_u` 由 `face_uv_project` 透传，锥顶不引入 u 跳变；超出该带的点（含另一叶）仍返回 `"face_loops_uv: cone projection is undefined at or beyond the apex"`，没有新增绝对 epsilon。`trim_face_domain`（`trim_domain.hpp:93`）为 `Cone3` 给出 `[0,2π]×[0,radius/tan(half_angle)]` 图卡，`u` 周期、`v` 非周期，四侧为 `{缝副本,缝副本,真实边界,塌缩}`。`split_face_curved`（`trim_face.hpp:2147-2179`）只把「单环、|环面积 - 半个图卡| <= 1e-9*图卡、环点只在 `v_lo`/`v_hi` 行且 `v_hi` 行恰一点」的锥面判为合成面并送入 `trim_face_split_domain`（空孔）；无切链按原样返回，其余锥面仍返回 `"split_face_curved: trimmed cone faces are not supported yet"`（context `(face.index(),0)`），不会把修剪锥面重开成整图卡。开放切链在缝配对失败后，若两端都在域侧且都不在周期缝上，则接受并把端点精确吸附到 `u_lo/u_hi/v_lo/v_hi`（`trim_face.hpp:1460-1513`）；一端在缝、另一端不在缝返回 `"split_face_curved: open cut crosses the seam"`，其余非边界到边界情形仍返回 `"split_face_curved: open cuts on a seam-only face"`。片段仍保持 `loops` 与 `loops_uv` 等长；塌缩边只留顶点行点，窄片 1 个（切链顶点端），宽片 2 个（切链端 + `u=2π` 后缝副本），所有 `v=v_apex` 点都在 `1e-12` 内求值到 `(0,0,2)`，但片段间不做顶点焊接或扇形。QA-21（`tests/unit/brep_trim_face_test.cpp`）用公开 `split_face_curved` 对 `u=0.7` 经线 `(0.7,0)->(0.7,2)` 断言：2 片、uv 面积 `0.7` 与 `2*(2π-0.7)=11.166370614359172`（`1e-9` 相对）、顶点行点数 1/2、所有顶点行点求值到 `(0,0,2)` 且误差 `<=1e-12`、两次运行 uv 与 3D 坐标逐位相同，共 32 条断言；Debug 与 Release 各 1001 个用例、670,383 条断言全绿，`/W4 /WX /utf-8` 零警告。**限制**：4b1 当时两个半片仍无法装配、锥操作数布尔门仍关、`curved_solid_volume` 与 `trimmed_face_boundaries` 仍拒绝锥面；这些限制已由 M3c-3c-4b2 解除（见下段与 ADR-0035）。`tessellate_cone_face` 的整底环扇形采样适用于带顶点片段；锥台片段的网格化已由 M3c-3c-4b3a 支持（见下段与 ADR-0036）。取舍见 ADR-0034，图卡/分割器背景见 ADR-0032，实测见 `docs/benchmarks/m3c3c4b1.md`。装配、布尔、体积与一般 twisted 交叉仍未支持（锥台修剪网格化见下段）；本行只关闭 M3c-3c-4b1 的锥面合成图卡、顶点投影与域侧开放切链范围，不得据此声称 M3c-3c-4 或 M3c-3 完成。

**M3c-3c-4b2（整锥面/平面切割：支持；M3c-3 未完成）**：`boolean_solid_curved` 现在接受整锥面操作数，仅当另一操作数全为平面且每对锥/平面满足 `curved_boolean_cone_plane_cut_supported`（`boolean_solid_curved.hpp:1445-1466`）：平面与轴垂直（`1e-9` 带内）或含轴（法向与轴归一化后 `|n·axis|<=1e-9` 且锥原点在平面上，容差由调用方给出）总接受，否则只接受与锥的保守包围球不相交的平面（球心 `origin+axis*h/3`、半径 `hypot(radius,2h/3)`、`h=radius/tan(half_angle)`；`x=1.5` 这类虽不切实体但触及包围球的平面也被拒绝，属有意保守）。整锥面须单壳、单侧面、单环且图卡为 `[0,2π]×[0,radius/tan(half_angle)]`（松弛 `1e-9*max(1,2π,|v_hi|+|v_lo|)`），否则报 `"boolean_solid_curved: cone operands must be whole cones; trimmed cone fragments are not supported"`（`boolean_solid_curved.hpp:296-325`）；锥/非平面操作数报 `"boolean_solid_curved: cone operands only support plane cutters"`（`boolean_solid_curved.hpp:2101-2105`），斜切平面报 `"boolean_solid_curved: cone cutters must be perpendicular to or contain the cone axis; oblique planes are deferred to M3c-3c-4b3"`（`boolean_solid_curved.hpp:2132-2134`）；含轴平面自 M3c-3c-4b3c-2 起接受（见下段与 ADR-0038）。交圆在 `split_solid_face_circle`（`split_solid.hpp:460-479`）解析求得：`t=(offset-dot(n,origin))/dot(n,axis)`、`rho=radius-t*tan(half_angle)`，中心落在平面上，轴投影给 `x_axis`、`y_axis=cross(n,x_axis)`；`|dot(n,axis)|>=1-1e-12` 视为垂直，`rho<=0`、非有限或不垂直返回 false。收割时对每个含切圆的锥片段补锥底 rim `CircleCurve3{origin, x_axis, cross(axis,x_axis), radius}`（`boolean_solid_curved.hpp:2152-2163`），使两组半片都闭合。装配侧 `assemble_curved.hpp:611-626` 在焊点后丢弃零长直边（`v0==v1 && (!arc || |sweep| < 2π-1e-12)`），整周 rim 保留，`loops_uv` 仍保留两份顶点副本；`trimmed_domain.hpp:194-249` 的 `trimmed_expand_collapsed_side`（第 385 行调用）补回缺失图卡角；`curved_volume.hpp:334-340,458-497` 的顶点扇形在塌缩行插角并跳过零面积三角形，整锥体积 `2π/3` 与切分片体积精确。QA-22（`tests/unit/brep_boolean_curved_test.cpp`）对 r=1、h=2 锥与盒 `{-2,-2,1}..{2,2,4}`（并集用 `{-2,-2,1}..{2,2,3}`）断言交 `π/12 = 0.2617993877991494`、差 `7π/12 = 1.8325957145940461`、并 `32+7π/12 = 33.83259571459405`，均 `1e-12` 绝对、单壳、`shell_is_closed_by_uses`、`validate_topology` 干净、体积为正、第二次运行逐位相同；当切圆缝点在 `u=0` 与 `u=2π` 的两份参数副本于 double 下舍入成同一点（如底心 `y=-2` 或 `|y|≥2.25`、半径 0.5；`y=+2` 通过）时，驱动在装配前返回 `unsupported "boolean_solid_curved: cone seam copies coincide at this placement; cone booleans at this offset are deferred to M3c-3c-4b3"`，不再暴露内部拓扑错误；重定心恢复该摆放留待 M3c-3c-4b3。Debug 与 Release 各 1009 用例、670,614 条断言全绿，`/W4 /WX /utf-8` 零警告。锥/锥、锥/torus/圆柱/球、斜切平面与修剪锥片段作为布尔操作数仍拒绝；修剪锥面网格化已由 M3c-3c-4b3a 支持（锥台片段；带顶点片段仍走 `tessellate_cone_face` 整环扇形），见下段与 ADR-0036。取舍见 ADR-0035，实测见 `docs/benchmarks/m3c3c4b2.md`。

**M3c-3c-4b3a（锥台修剪面网格化：支持；M3c-3 未完成）**：`tessellate_cone_face` 仍只服务带顶点的整环扇形，但由 `boolean_solid_curved` 产生的锥台片段现在能走修剪面路径。此前 `tessellate_refine_trimmed_edges` 与 `tessellate_trimmed_face` 用参数中点的曲面点量弦高：锥台两条 rim 独立采样（底 72、切 51），参数中点落在两条 `v` 行的平均处，不是弦的曲面点；`z=1` 下段最终检查实测参数弦高 `9.1028e-3`（9.1 倍 deflection），同方位/轴向高度的曲面距离仅 `1.09421e-3`（1.09 倍，约 8.3 倍小），参数判据分裂 1032 条边（正好 `8*121+64` 预算）仍失败，几何判据只需 13 条。新增 `detail::tessellate_cone_radial_sag_square`（`tessellate.hpp:1488`）把点投影到同方位/轴向高度的锥面点并返回平方距离；仅对 `Cone3` 且投影成功时返回值，其余曲面、空曲面或投影失败返回 `nullopt` 并保留参数判据。两个调用点都改：分裂判据在 `tessellate.hpp:1602-1605` 覆盖参数值，分割点仍是参数中点的 `surface_middle`，sag 限仍为 `0.9*deflection`（`:1514`），预算仍为 `8*T+64`（`:1543`），边界边仍不分裂；最终检查在 `:2039-2042` 覆盖参数质心值，阈值仍为 `deflection`（`:2043`），拒绝消息仍为 `unsupported "tessellate: trimmed face does not follow the surface"`。该距离是同方位/轴向高度曲面点的距离，是真实最近曲面距离的保守上界：可能多分裂，但不会少分裂或放过超差网格；没有新增 epsilon。锥台两条 rim 的 72/51 个采样由既有 `add_zipper`（`:1281`，`nb+nt-2` 个三角形，`:1285`）按较小 `u` 交替缝合，不需要新的拼接代码，rim 顶点仍是相邻面采样的同一批顶点。`split_solid_by_plane` 的锥台片段 cap 与侧面共用同一条闭合切圆，早期两条网格路径各自求值，glibc 上末位不同（214 顶点/304 三角/122 条边界边 vs 134/264/0）；现在 `tessellate()` 对含锥面的实体把闭合整圆边上的网格点吸附到该圆的均匀采样，并按精确 double 合并重合点、删除退化三角形，split 行重新纳入矩阵并在各平台水密。带顶点的片段继续由 `tessellate_cone_face`（`:717`）的整环扇形处理，矩阵中交、两处顶点交与整锥都只有 1 个解析顶点；若顶点环进入修剪路径，`"tessellate: trimmed curved face boundary is not rectilinear"`（`:1771-1774`）仍拒绝。修剪网格总三角形上限仍为 2,000,000（`:955`）。QA-13 切圆柱仍 894/449，规范 box/cylinder/torus 仍 12/8、88/46、1152/576，非锥面逐位不变。本切片 12 行矩阵（QA-22 交/差/并、平移差、两处顶点交、整锥，以及 split-solid 五行）全部水密、无边界/非流形边、`triangle_face` 有界、二次网格逐位一致；最大绝对体积误差 `2.917e-3`（split z=1.5），最大相对误差 `5.069e-3`（z=1.5 顶点交，体积小），体积、计数与解析值见 benchmark。Debug 与 Release 各 1014 用例、673,425 条断言全绿，`/W4 /WX /utf-8` 零警告。取舍与上界论证见 ADR-0036，实测矩阵见 `docs/benchmarks/m3c3c4b3a.md`。本行只关闭 M3c-3c-4b3a 的锥台修剪面网格化范围，不得据此声称 M3c-3c-4b3 或 M3c-3 完成。

**M3c-3c-4b3c-1（整环面被斜切平面贯穿：支持；M3c-3c-4b3c 未完成）**：`boolean_solid_curved` 现在接受整环面（单壳、单环、无洞）对全平面操作数、且平面与环轴既不垂直也不含轴（归一化后 `|n·axis|` 距 0 与 1 都大于 `1e-3`）的倾斜切割。此类切割的闭合链在 `v = 0` 缝上以两个不同的横向 `u` 穿越，`split_face_curved` 的窗口重接会留下不在环面上的弦，因此在布尔驱动内把图表 `v` 原点移到切割未覆盖的最宽自由带：`Torus3::v_origin`（`include/geom/surfaces/analytic.hpp:217`）只平移参数，`make_torus` 在新原点重建两条缝边（`include/geom/brep/primitives.hpp:588-675`），`face_uv_project` 投影时减去原点（`include/geom/brep/face_uv.hpp:225-226`），`v_origin == 0` 时逐位不变。`curved_boolean_rechart_twisted_torus`（`boolean_solid_curved.hpp:1862-1980`）对每条 SSI 链取 `v` 区间、合并后由 `trim_face_periodic_free_midpoint`（`trim_face.hpp:1287-1353`，最多 4 段、自由间隙至少 `2*margin`）选最宽带中点并重建环面，重建后必须仍为一个实体，否则报 `invalid_topology "boolean_solid_curved: re-charted torus must have exactly one solid"`；只重定一次，非零原点不能再重定。重定后递归仅在两处站点把默认 `false` 的内部参数 `allow_recharted_torus` 置真（`boolean_solid_curved.hpp:1997-2002`、`:2110-2147`），公开调用仍要求精确的垂直/含轴族；即使传 `true`，`curved_boolean_torus_plane_cut_recharted` 仍重检 `1e-3` 近对齐带，因此同一 pass 内一个真正的斜切面不能放宽另一个近平行/近轴平面的拒绝；直接传 `true` 只对真正斜切的平面绕过族判定而无重定，属未支持的逃生口。缝交点由 `curved_boolean_refine_torus_seam`（`:939-974`）沿平面做 Newton 修正并检查残差，再重基伙伴链并剔除 `2*tolerance` 内的近缝采样（`:2358-2409`），否则两圈 rim 不能焊合。近对齐（`|n·axis|` 距 0/1 在 `1e-3` 内）、覆盖整圈 `v`、自由带不足、覆盖段超过 4 段、非整环面、非平面伙伴、相切与未命中仍在配对前返回 `unsupported`，消息与整类清单见 ADR-0037；原始 twisted 链仍由 `split_face_curved` 以 `"...twisted seam crossings are deferred to M3c-3c-4b3c"` 拒绝。新增用例 `curved boolean: torus cut by a tilted plane is re-charted`（`tests/unit/brep_boolean_curved_test.cpp:1742`）用 R=1、r=0.5 环面与 `z=0.3x` 倾斜板、容差 `1e-9`：交、差各落在 `π²/4 = 2.4674011002723395` 的 `5e-3` 相对内，并集落在 `256 + π²/4` 内，两次运行逐位相同且 `face_pairs > 0`；实测交 `2.459259398081`、差 `2.468547259432`、并 `258.468547259432`，重定原点 `1.8620149558509749`。Debug 与 Release 各 1031 用例、674,604 条断言全绿，`/W4 /WX /utf-8` 零警告。取舍见 ADR-0037，实测见 `docs/benchmarks/m3c3c4b3c.md`。反向减法仍因既有的 `"boolean_solid_curved: flipped curved fragments are not supported yet"` 拒绝；torus/torus、相切与多 twisted 仍留给 M3c-3c-4b3c 的后续切片；锥轴平面/顶点已由 M3c-3c-4b3c-2 关闭（见下段与 ADR-0038）。本行只关闭 M3c-3c-4b3c-1，不得据此声称 M3c-3c-4b3c 或 M3c-3 完成。

**M3c-3c-4b3c-2（整锥含轴平面切割：支持；M3c-3c-4b3c 未完成）**：整锥面现在除垂直平面外也接受含轴平面切割。`detail::curved_boolean_cone_plane_contains_axis`（`boolean_solid_curved.hpp:1428-1443`）先归一化平面法向与锥轴，要求 `|dot|<=1e-9`（`kCurvedBooleanConePerpendicularSlack`），并用调用方容差检查锥原点在平面上；`curved_boolean_cone_plane_cut_supported`（`:1445-1466`）在原有垂直分支之后先接受该情形（`:1458`），再落到包围球保守拒绝。含轴平面与锥侧面的交线是两条精确母线：既有 SSI 直接给出两条经线，不合成新链，分割/修剪/装配沿用 4b2 路径。内层面对面循环以 AABB 预筛（`:2117`，`curved_boolean_bounds_overlap`）跳过不可能相交的配对；装配后的缝副本守卫对锥顶开例外（`:2682-2697`）：两条切割经线在锥顶相会，副本点与锥顶的欧氏距离 `<= tolerance` 时不再报 `"cone seam copies coincide"`，例外只作用于该配对，不放宽其他守卫。新增六个切割用例（净 +5，替换两个旧用例）（`tests/unit/brep_boolean_curved_test.cpp:936-1084`）用 r=1、h=2 整锥与盒 `{0,-1.5,-0.5}..{1.5,1.5,2.5}`、容差 `1e-9` 实测（体积为返回 B-rep 的 `curved_solid_volume` 实测值）：差 `3/64/63`、`1.0471975511965941`，交 `4/66/64`、`1.0471975511965979`，并 `8/76/71`、`14.547197551196593`（解析 `π/3` 与 `13.5+π/3`），均单壳、`validate_topology` 干净、零长 3D 边 0、第二次差集体积逐位相同；旋转轴 `+x` 与平移到 `(0,5,0)` 的差集体积同为 `1.0471975511965941`、`3/64/63`。近锥顶盒、窄于锥径的切面与含缝射线的切平面仍确定性 `unsupported`，分别由下游 `split_face_curved`、`trim_face` 与自交守卫拒绝；斜切（椭圆）平面仍在门处报 `"boolean_solid_curved: cone cutters must be perpendicular to or contain the cone axis; oblique planes are deferred to M3c-3c-4b3"`（`:2132-2134`）。Debug 与 Release 各 1038 用例、674,758 条断言全绿，`/W4 /WX /utf-8` 零警告。取舍见 ADR-0038，实测见 `docs/benchmarks/m3c3c4b3c2.md`。反向差、斜切/偏移平行平面、锥/锥、锥/torus/圆柱/球、锥片段操作数、专用锥顶诊断与同面双 pole-run 合并仍未支持；本行只关闭 M3c-3c-4b3c-2 的整锥含轴平面切割，不得据此声称 M3c-3c-4b3c 或 M3c-3 完成。

依赖检查：M0/M1a 的公开头文件不依赖 doctest；`Result` 只用于可失败构造与算法
错误返回（`Affine::inverse`、`boolean2`、`split_segments`、`cdt2` 等）；谓词之外
无全局 epsilon。

**M3.5a 性能切片（2026-11-23，Release 实测）：** QA-4 BVH 构建 1,372→287–300 ms（单次分箱 + SoA + 顶层确定性并行）；raycast 0.45→0.66–0.67 Mray/s（约 1.5×；0.9 与 8 Mray/s 未达，单射线延迟下限实测 0.87–0.91，packet 留后续；节点 224 B，盒子剪枝用 `best*(1+1e-12)` 保守松弛，浮点子盒因 1 ulp 漏命中被否决）；QA-10 盒网格化 0.22→1.46–1.65 Mtri/s（7–7.6×，盒快路径与通用路径逐位一致）；QA-1 未改动代码，实测 887–1,037 ms（仍 FAIL 80 ms）；QA-9 未改动 9.6–19.5 ms（仍 FAIL 100 µs）。ADR-0039、`docs/benchmarks/m3-5.md`。

### 16.4 M4 曲面缝隙愈合（M4a + M4b-1 + M4b-2 + M4c-2 + M4c-3a + M4c-3b + M4c-3c）与 M4d-1 平面 profile 拉伸（2026-11-24 / 2026-11-28）

**M4a（解析曲面缝隙：支持；torus 缝隙与 apex/pole gap 延后）**：`heal_brep` 在平面事务之上接受面类型 `Plane3`/`Cylinder3`/`Cone3`/`Sphere3`/`Torus3` 与边曲线 `kNoGeometry`/`LineCurve3`/`CircleCurve3`，其他类型（含 NURBS）在修改前以固定 `unsupported` 消息拒绝；配对仍按 `max_gap` 与 `(gap,sum,keep,drop)` 互近邻，载体由 `detail::heal_surfaces_coincide` 在 `max(options.tolerance, 1e-12*surface_scale)` 内比较（平面恒相容；圆柱比半径/轴/轴线偏移，球比半径/球心，锥比半径/半角/轴/顶点，torus 比双半径/轴/中心），并检查边界边三点落在各自所属面的曲面上、保留曲线穿过焊后端点；中心对称载体上的 gap 并列只在邻面非 `Plane3` 时用焊后遍历方向挑出唯一相容候选，否则仍报 `ambiguous_gap`，平面行为不变。焊接后对目标实体的每个脏面（拥有与焊后顶点相邻的边的面）重建 pcurve：三维路径投影并按 `previous_u`/周期展开，反向 coedge 反向、极点/锥顶借用邻点 u、周期缝整周回描平移 2π、圆弧至少保留一个内点，每条 coedge 至少两点；三维载体保留。闭合整圆 rim（`v0 == v1`）在边界表与白名单已知后、`heal_plan`/修改前返回 `unsupported "heal_brep: closed gap edge cannot be paired; split the rim first"`（context 为边索引与 0），`detail::heal_plan` 对直接调用者仍保留零长 `invalid_topology`，heal 内不拆分。三个 Release 验收：圆柱（gap `1e-6`，V/E/F `8/10/4→6/8/4`）体积 `6.2831884487723997` 对 `π*(2+gap)` 相对 `2.5e-14`、`max_closed_gap=9.9999999991773336e-07`；四片 lune 球（赤道分离 `1e-6`，`6/8/4→4/6/4`）`4.1887902047863808` 对 `4π/3` 相对 `2.3e-15`；锥带终止于顶点（斜缝 `8.9442719102563569e-07`，`7/8/3→5/6/3`，5 顶点且恰一顶点在 `(0,0,2)`）`2.0943951023931864` 对 `2π/3` 相对 `4.2e-15`；三者 `chi == 2`、`validate_topology` 干净、4 条边界边→2 焊点/2 缝合边、二次 heal 幂等、重复运行逐位一致。Release 目标过滤 `heal:*,curved volume:*,tessellate:*,validate:*` 为 68 用例、4,274 条断言、0 失败、1,000 跳过；全量 Debug/Release 只在里程碑评审运行。平面 QA-12 数值与消息均未变；未新增用于焊接或载体判定的全局 epsilon（`face_uv` 读取仅新增 1e-12 的图表接缝角度容差，不参与几何判定）。torus 缝隙（v 周期、双半径）、顶点/极点缩成一点的 apex/pole gap、NURBS 与曲面重拟合仍延后（torus 仅通过面类型白名单）；本行只关闭 M4a 的解析曲面缝隙范围，不得据此声称 M4b 或全部曲面缝隙完成。契约见 ADR-0026 补遗，实测见 `docs/benchmarks/m4a-healing.md`。

**M4b-1（2026-11-24，闭合 rim 与 torus 缝隙：支持；apex/pole、partial-u 延后）**：本段取代上段的闭合 rim 拒绝与 torus 延后结论。`heal_brep` 在边界表、白名单与载体门禁通过后、`heal_plan` 前，对目标实体的每条 `v0 == v1` 边界边在私有 `SolidEditor` 副本上按参数中点 `edge.t0 + 0.5*(edge.t1-edge.t0)` 调 `split_edge`，工作副本的边界表与 `report.boundary_edges` 随之重建（圆柱 2 条闭合缝边→4、torus 半体 4→8），调用者输入保持逐位不变；焊接改为端点定向（`{keep.v0→drop.v0, keep.v1→drop.v1}`，反向时交叉），同缝后续配对若焊点已反向占用则交换该对 keep/drop 与焊点两端，使保留载体始终终结于自己的顶点，旧的 `normalize_weld` 删除；pcurve 重建在闭合边共线简化后仅剩两端、且中间采样与端点的 u/v 跨过图卡中点（|Δ|>π）时改存 1/3 与 2/3 采样，避免前向扫掠被折回上一列把 rim 压成尖刺。验收：圆柱闭合 rim（输入 V/E/F `4/6/4`，拆分后 `6/8/4`，愈合 `4/6/4`，`max_closed_gap = 9.9999999991773336e-07`）体积 `6.2831884487723997` 对 `π*(2+1e-6)` 相对 `2.5e-14`、`chi == 2`、愈合后无边界边、2 焊点/2 缝合边；torus 开缝带（`8/10/4→6/8/4`）体积 `2.3561944901923608`、`5.4334195273316128`、`0.8635058157199863`，表列验收锚相对闭式最大 `6.8e-15`、实测返回闭式最大 `1.0e-14`、`chi == 2`；torus 闭合 rim 半体（输入 `4/6/2`、4 条闭合缝边，拆分后 `8/10/2`、8 条边界边，愈合 `4/6/2`）体积 `4.934802200544679` 对 `π²/2` 绝对 `≤1e-12`、4 焊点/4 缝合边、**`chi == 0`**——计划/简报曾误写为 2，`euler_characteristic`（`validate.hpp:905-959`）为 `V-E+F-(L-F)`，闭合 torus 的 `V=4,E=6,F=2` 给出 0，文档与 benchmark 均以 0 为准。拒绝路径的返回语义是：拆分在工作副本，失败时 `HealResult::brep` 是调用者原始输入（完整指纹逐项不变），`report.boundary_edges` 却是拆分后的工作计数（圆柱 4、torus 半体 8），且 `changed == false`、`welded_vertices == sewn_edges == 0`；Task 6 的锁测试同时钉住 `max_gap=1e-12` 的 `gap_too_large` 与 `max_tolerance=1e-9` 的 `invalid_result "heal_brep: tolerance cap exceeded"`。Release 快速通道 `*heal*` 为 91 用例/1,866 断言、`*torus*` 为 59/10,754、合并 145/12,440、0 失败；全量 Debug/Release 各 1074 用例 / 680,503 断言，0 失败。apex/pole gap 归 M4b-2，fillet/chamfer/shell 更晚，NURBS 与 partial-u 不做；契约见 ADR-0026 补遗，实测见 `docs/benchmarks/m4b-healing.md`。

**M4b-2（2026-11-24，极点与点隙：支持；多壳点隙延后）**：本段取代上段把 apex/pole gap 归入未来的结论。两个新入口是 `SolidEditor::dissolve_edge` 与 `detail::heal_weld_point_gaps`：前者只接受**同一个 loop 内**使用的边（pinch seam 正反各一次），移除该 loop 中这条边的全部 coedge、保留端点并重定位 loop `start`；跨两个 loop 的流形边会留下两个开口 loop，故以 `unsupported` 拒绝，移除最后一条 coedge 以 `invalid_topology` 拒绝；同 loop 单次使用的边虽可 stage，但会让相邻 coedge 的端点不再相接，`commit` 对 dissolve 触及的 loop 检查 coedge 链顶点连续性，不连续时以 `invalid_topology "loop coedge chain is not vertex-continuous"` 拒绝发布；后者在闭合 rim 拆分之后、`heal_plan` 之前对目标实体的边界顶点做 `max_gap` 严格门禁的并查集聚类，把簇焊到最小索引根、把簇直径带入保留顶点容差（直径端点不含根时先合并较高索引端点），簇外仍有边界顶点落在 `max_gap` 内的簇则留给配对焊接，避免把可缝合的 rim 误判成点。球面反投影的纬度同时改为 `atan2(axial, hypot(x, y))`（不用 `asin(axial/radius)`），方位角在径向分量 `<= radius*1e-12` 时沿用 `previous_u`，使极点 rim 在 pcurve 上可分辨。报告语义随之变为：`welded_vertices` 对点簇计入**每个成员**（针孔两个顶点合成一个存活焊点记 2），`boundary_edges` 是点隙后的工作计数，新增 `collapsed_edges` 记录点隙消解的边界边。验收覆盖极点 `(1e-8, 5e-9)`、`(5e-8, 2.5e-8)` 与 `(1e-4, 5e-5)`（显式放宽 `max_gap`），以及针孔 r0=0、r0=1e-6；r0=1e-6 在 `max_gap=1e-9` 下必须返回 `no mutual pair` 而不是假成功，在 `max_tolerance=1e-9` 下必须返回 `tolerance cap exceeded` 且不改动输入。无效解析曲面在规划前以 `surface is invalid` 拒绝（`context_a` 为曲面存储索引；只校验提供 `is_valid()` 的圆柱/锥/球/torus，`Plane3` 不校验）。限制是单壳、只消解边界边；多壳点隙、partial-u、NURBS、fillet/chamfer/shell 仍延后。契约见 ADR-0026 补遗，实测见 `docs/benchmarks/m4b2-healing.md`。

**M4c-2（2026-11-26，开壳与斜面实体抽壳：支持；fillet 延后）**：本段取代 ADR-0041 在 M4c-1 记录的两处抽壳限制，`shell_solid: open faces are not supported in M4c-1` 与 `shell_solid: only axis-aligned faces are supported` 不再出现。`shell_solid` 接受单壳、闭、凸、全平面实体（含斜面）与任意非空真子集 `open_faces`：内腔取各面向内偏移壁厚的半空间与包围种子盒之交，开口面的内腔半空间沿外法向再放松一个壁厚，使凹腔穿透该面；结果统一为 `A - cavity` 的正则化差，开口结果 `cavity_shells == 0` 且为单壳，轴对齐闭实体保留直接内缩盒捷径。重复的 `open_faces` id 只计一次；全部面开口以 `Errc::unsupported`（`shell_solid: at least one face must stay closed`）拒绝；曲面或非平面、非凸、开或多壳输入、非 `LineCurve3` 的倒角边（全平面实体的壳边必为直线）、死或外来开口面、无可测内腔仍在修改前拒绝且不改输入。**fillet（含变半径）明确留 M4c-3**，继续拒绝多平面拟合。实测（分支 `sdd/m4c2`，提交 `00d4394^..72e0d3c`，补丁树 `4575ce0` + Task 7 bench；体积守卫修正后 `*shell*` 52 例）：Debug `*shell*` 52 用例/531 断言，Release `*shell*` 52/1,923，Debug 通道 `*shell*,*half_space*,*blend*,*editor*` 92/953，全量 Release 1,151 用例/682,724 断言、0 失败；QA 文件 54 断言（46 + 8）。体积锚：开顶盒 `2x3x4` t=0.25 为 `9.9375`、相对两面开盒 `9.0`、斜面四面体 a=2 t=0.1 为解析值 `0.740147367097487`、QA 开顶盒 `2x2x2` t=0.25 为 `4.0625`、缩小 1e-5 的开顶盒 `2x3x4` t=2.5e-6 为 `9.9375e-15`；Release 基准闭壳 100³ t=1 体积 `58,808`、开顶 `49,204`。契约见 ADR-0041 的 M4c-2 extension，实测见 `docs/benchmarks/m4c2-shell.md`。

**M4c-3a（2026-11-26，盒体等半径圆角：支持；顶点圆角、变半径、一般凸/曲面延后）**：本段只关闭盒体圆柱圆角这一窄范围。`fillet_edges` 对单壳、闭、凸、全平面、轴对齐盒体的同一平行边族（1–4 条边）做精确等半径圆角：重复 id 合并、结果与选择顺序无关，每条选中边生成一个 `Cylinder3` 四分之一圆柱面，两个端盖面与四个侧面只重建一次并以 `CircleCurve3` 圆弧修剪，经 `assemble_curved_solid` 装配、`validate_topology` 干净后才返回；全程不调用布尔运算，也不以面片拟合圆柱。体积与拓扑闭式可验：`Vol = abc - k(1-π/4)r²L`，`V=8+2k`、`E=12+3k`、`F=6+k`、`χ=2`，四边结果 `16/24/10`。空选择先于选项校验返回 `unsupported "fillet_edges: at least one edge is required"`（空 + 默认 `FilletOptions{}` 不得把默认半径 0 报成 `degenerate`）；非有限/非正半径或容差、非盒或斜置/曲面实体、混合边族、非角边、死边、共享顶点与 `r ≥ 0.5*min(截面边长)`、双侧角侧面余宽 `< tolerance` 均在装配前以稳定 `Errc` + 消息拒绝，成功与失败路径都不改输入。实测（分支 `sdd/m4c3`，代码提交范围 `0fbe889..624bc44`，Task 4 未改库源码，仅新增基准、CI 接线与文档）：Debug `*fillet*` 8 用例/887 断言、Release `*fillet*` 8/887、Debug 通道 `*fillet*,*blend*,*editor*` 56/1,397，全量 Release 1,159 用例/683,611 断言、0 失败（880 s）；全量 Debug 仍 PENDING（套件含已知 >20 分钟用例，不以通道结果冒充全量通过）。体积锚（2x3x4，r=0.25）：单边 `23.946349540849312`、四边 `23.785398163397282`，均在计划锚 `23.94634954084936`/`23.78539816339745` 的 1e-9 内。Release 基准 100³ 盒四竖边 r=1：`7.587/8.247/12.766 ms`，体积 `999914.159265358` 对解析值 `999914.159265359` 的相对误差 `1.1e-15`。顶点圆角（三边交汇）、变半径、凹边、一般凸/曲面操作数、倒角角度、偏移与扫掠留 **M4c-3c**。契约见 ADR-0042，实测见 `docs/benchmarks/m4c3-fillet.md`。

**M4c-3b（2026-11-27，凸棱柱竖边圆角：支持；其余 fillet 延后）**：本段只关闭凸棱柱竖边这一窄范围。`fillet_edges` 在盒体路径之后识别单壳、闭、凸、全平面棱柱：两个端盖法向相反、共轴且环相同，截面为严格凸多边形（精确谓词，不做容差扫描；顶点数 3–64，每个端盖环顶点恰有一条竖边，侧面不沿高度拆分）；可圆角边为平行棱柱轴的竖边。接受竖边的任意非空子集，重复 id 合并、结果与选择顺序无关，整组同一半径。每条选中竖边生成精确 `Cylinder3`（轴平行棱柱轴、圆心在内角平分线上、与两侧平面相切），两端由端盖平面内的 `CircleCurve3` 圆弧修剪；两个端盖环与各侧面只重建一次，经 `assemble_curved_solid` 装配，仅在 `validate_topology` 干净后返回；全程不调用布尔运算，也不以面片拟合圆柱。体积与拓扑闭式可验：`Vol = A*h - h*Σ r²(cot(θ_i/2) - (π-θ_i)/2)`（`θ_i` 为被选角内角），`V=2n+2k`、`E=3n+3k`、`F=n+2+k`、`χ=2`；64 边形全选为 `256/384/130`。半径限制是逐角的 `r*cot(θ/2)` 严格小于两条邻边长，不设全局内切圆半径上限（三角形单角 `r=0.6` 可成功，已由测试钉住）；所有角修剪后每条边还须保留 `length - left_trim - right_trim > tolerance` 的正宽度，否则拒绝而不是产生薄片面。空选择先于选项校验返回 `unsupported "fillet_edges: at least one edge is required"`；非有限/非正半径或容差、非盒非棱柱、非竖边、`r*cot(θ/2)` 超出邻边、修剪后侧面过窄、死边均在装配前以稳定 `Errc` + 消息拒绝且不改输入；装配失败以 `invalid_topology "fillet_edges: fillet could not be assembled"` / `"fillet_edges: fillet produced an invalid solid"` 防御性拒绝。实测（分支 `sdd/m4c3b`，代码提交范围 `2f5a258^..b77cd88`，Task 4 未改库源码，仅新增基准、CI 接线与文档）：Debug/Release `*prism*` 各 12 用例/103 断言（该过滤器还命中 1 个既有倒角用例，且棱柱文件有 3 个用例名不含 “prism”；文件本身新增 14 用例/132 断言），Debug/Release `*fillet*` 各 22/1,019，全量 Release 1,173 用例/683,743 断言、0 失败；全量 Debug 仍 PENDING（套件含已知 >20 分钟用例，不以通道结果冒充全量通过）。Release 基准 64 边形（半径 2、高 10）全 64 竖边 `r=0.05`：`11.683/14.477/15.385 ms`，体积 `125.461876478546259` 对解析值 `125.461876478546088`（相对约 `1.4e-15`）。相邻非竖边混合、球面顶点混合、变半径、非凸/多壳/曲面棱柱与一般操作数留 **M4c-3c**。契约见 ADR-0043，实测见 `docs/benchmarks/m4c3b-fillet.md`。

**M4c-3c（2026-11-28，盒体全部 12 边倒圆与球面角片：支持；部分角、混合边族、变半径与一般操作数延后）**：本段只关闭"轴对齐盒体全部 12 条边"这一闭盒情形，也关闭 M4c-3a/3b 留下的"三边交汇顶点圆角"延后结论（仅限 12 边全选）。`fillet_edges` 在盒体族路径之前识别该情形（去重后恰 12 条、全部存活、端点按 `max(64*tolerance, 1e-12*scale)` 匹配盒角、集合相等、顺序无关、重复 id 合并），直接构造 26 个曲面片并一次 `assemble_curved_solid` 装配：6 个内缩平面矩形（仍在原平面上、另两坐标内缩 `r`）、12 个精确 `Cylinder3` 四分之一圆柱面（轴平行原边、两端由球面大圆弧修剪）、8 个精确 `Sphere3` 球面八分片（球心在盒角内缩点、极轴取 ±e_x（`axis_direction(0)*sign[0]`，使 x 向切点成为极点）、三条边界为过球心平面的四分之一 `CircleCurve3` 大圆弧；球心落在相邻圆柱轴上，球/柱交线恰为大圆，无需 SSI 求解）；所有边界均为精确几何（24 条直线以一次 NURBS 折线精确表示、24 条大圆为 `CircleCurve3` 弧）；全程不调用布尔运算、SSI 或面片拟合，`validate_topology` 干净后返回 `filleted_edges == 12`。拓扑与体积闭式可验：`V=24`、`E=48`（24 条切线 + 24 条大圆弧）、`F=26`（6+12+8）、`χ=2`；令 `A=a-2r` 等，`Vol = ABC + 2(AB+BC+CA)r + π(A+B+C)r² + 4πr³/3`，`100³/r=1` 为 `999743.8170303602`。范围：轴对齐盒、恰 12 边、单一半径且严格 `0 < r < 0.5*min`；`r ≥ 0.5*min`（含相等）返回 `unsupported "fillet_edges: radius must be less than half the smallest box dimension"`，死边（无论选择是否完整）在形状识别之后、选择诊断之前返回 `index_out_of_range "fillet_edges: edge does not belong to the solid"`，部分/混合选择不回退到部分倒圆而仍走既有盒族/棱柱诊断。近极限半径（`0.5*min - 1e-9`）几何有效但 `tessellate` 会因 `2e-9` 宽平面条报 `degenerate "tessellate: planar face triangulation failed"`，属已知限制。控制器在 Task 2 之后修正了 `mass_properties` 的球面放行：最初对所有 `Sphere3` 面豁免，破坏了 `brep_coverage_test` 对未修剪曲面面的既有拒绝（`tests/unit/brep_coverage_test.cpp:1645`）；`7f9df10` 以 `detail::tessellate_face_is_sphere_patch`（单环、恰三条非闭合 `CircleCurve3` 弧）收窄豁免，圆柱/锥/torus 门槛不变，`07cb196` 再用测试钉住诊断与谓词。证据：Debug/Release `rounded box*,sphere patch*` 各 11 用例/1,862 断言、0 失败，全量 Release 1,184 用例/685,605 断言、0 失败；全量 Debug 非门禁、未运行（套件含已知 >20 分钟布尔用例）。Release 基准 `100³` 全 12 边 `r=1`：`29.784/31.382/33.426 ms`，体积 `999743.817030359060` 对解析值（相对约 `1.2e-15`）。分支历史 `0b854c1..dc7c82e`：Task 1 `2cb37df`、Task 2 `c536f32` + `f5d40c9`、Task 3 `78c3726`、控制器 `7f9df10`/`07cb196`/`dc7c82e`；Task 4 的基准、CI 与文档随后单独提交。契约见 ADR-0044，实测见 `docs/benchmarks/m4c3c-rounded-box.md`；部分角选择、混合边族、变半径、非盒/凹操作数与一般 rolling-ball 混合留 **M4c-3d**。

**M4d-1（2026-11-28，平面 profile 直线拉伸：支持；斜向/参数化扫掠延后）**：本段是建模算子而非愈合路径，记录 §8.7 扫掠类里 extrude 的第一窄片。`extrude_profile(plane, profile, height, tolerance)` 直接构造闭合 B-rep：端盖为"多边形 + 孔"平面面、侧壁为每环边一个四边形，拓扑闭式 `V=2N`、`E=3N`、`F=N+2`、`χ=2`，体积 `(A_outer - Σ A_holes) * height`；外环任意绕向归一为逆时针、孔归一为顺时针，`ring_orientation2 == 0` 与重复顶点分别以 `degenerate` 拒绝。构造任何面之前以 `triangulate_polygon2` 对归一化环做简单性证书（失败即 `degenerate "extrude_profile: profile is not a simple polygon with holes"`），因此环自交、孔在环外、孔嵌套都在此被拒；证书三角化经 `AssembledFace::triangulation` 复用给两个端盖（底盖经 `detail::extrude_reverse_triangulation` 镜像加末两位交换得到 `-normal` 绕向），装配器校验索引/绕向/覆盖面积并在焊接或绕向归一改变顶点序时回退重算。拒绝契约全部为构造前固定 `Errc` + 消息，装配失败统一为 `invalid_topology "extrude_profile: solid could not be assembled"`；孔相切、耳切 O(n²)、斜向/方向向量拉伸、revolve/loft/sweep 与自交修复留 M4d-2。实测（分支 `sdd/m4d1`，代码提交范围 `8df76cf..63e5cfe`：Task 1 `ad11c24`、Task 2 `c223ef2`+`9ab7000`、Task 3 `c536cca`、复用 `63e5cfe`；Task 4 与回退 pin 提交仅新增基准、CI、文档与两条回退测试）：Debug `*extrude*` 14 用例/99 断言，过滤通道 `*extrude*,assemble:*,*triangulate2*` 49/10461，全量 Release 1,208 用例/685,744 断言、0 失败，全量 Debug 非门禁未运行；证书复用使 512+256 profile 的 20 次计时从 439226 us 降到 176075 us（2.49x）。Release 基准：1024 边形 `286.401/297.212/322.401 ms`、体积 `314.157294036708493` 对解析值 `314.157294036709118`；512 边形 + 256 孔 `126.939/143.930/152.921 ms`、体积 `235.619448841109261` 对 `235.619448841111847`；证书单独 `103.813/127.637/152.904 ms`（768 三角形）。契约见 ADR-0045，实测见 `docs/benchmarks/m4d1-extrusion.md`。

**M4d-2 已实现（参数路径扫掠与两端截面放样，面片化，范围限定）**：`sweep_profile(path, profile, facet_tolerance, tolerance)` 让平面 profile（可带孔）沿任意 `NurbsCurve` 路径走，`loft_between(start_plane, start_profile, end_plane, end_profile, tolerance)` 在两片平行同向截面之间放样。采样由 `detail::sweep_stations` 做自适应二分：区间中点的弦高必须落在 `facet_tolerance` 内，相邻站转向超过 45° 继续细分，深度上限 24、站数上限 65537；`detail::sweep_sections` 用双反射法传播旋转最小化标架（RMF），profile 不随路径自旋。几何完全面片化：每对相邻站、每个环边出两个三角形，直路径比同 profile 的 M4d-1 棱柱多 `N` 个环边与 `N` 个面——这是有意的单一路径，面结构不依赖某个带是否共面。面片交给 `assemble_solid` 当普通平面面装配，因此结果是普通 `Brep`：布尔、质量属性、剖分、校验全部照常工作；端盖把证书三角化作为 `AssembledFace::triangulation` 复用，底盖通过 `detail::extrude_reverse_triangulation` 镜像。**自交证书**在装配前运行 `detail::faceted_self_intersects`：三角形几何法向与所属带应有外向不一致即为折返（管半径超过路径曲率）；两个不共享顶点、非相邻带的三角形若相交为线段即判为穿越；`coplanar` 与 `touching` 接受。放样额外要求端截面 profile 的环边方向不翻转（相对起始截面点积为正），否则相邻带穿越不被成对测试覆盖。放样对应关系是"环 `r` 的第 `i` 个顶点连第 `i` 个顶点"，两侧先归一绕向且保留调用方首顶点，故调用方通过选择首顶点决定对应。拒绝契约全部在构造前面向输入：facet 容差/容差非有限或非正、路径退化、profile 非有限、环布局畸形、环面积为零、重复顶点、非简单 profile、特征小于容差、折返或穿越、装配失败，各自固定 `Errc` + 固定消息（`sweep_profile: ...` / `loft_between: ...`）。范围限制：结果是面片而非理想扫掠面，体积对 facets 精确而非对理想形状；证书是面片级粗判而非证明，看不见只存在于理想曲面上的相交，且带孔的端盖不向证书贡献三角形（桥接三角形细长，会在环状 profile 上误报），只有无孔端盖参与端盖-带检测；放样中小到不翻转任何环边的扭转会被接受；扫掠开销随站数增长，证书对重叠 owner 对做包围盒预筛。实测（分支 `sdd/m4d2`，代码提交 `9ae7a34` 采样标架、`b1d57dd` 面片与扫掠、`56b7944` 放样、`eb1d2a8` 自交证书）：Debug `*sweep*,*loft*,*faceted*` 36 用例/353 断言，M4d-1 通道 `*extrude*,assemble:*,*triangulate2*` 50/10467；Release 全量（门禁）1242 用例/685998 断言，0 失败，退出 0；Release 基准（`bench/bench_m4d2.cpp`，5 次取最小/中位/最大）128 边形沿 3 次样条路径（47 站）为 `853.428/920.875/940.076 ms`、体积 `65.131432`，2×2 到 1×1 方形放样为 `0.144/0.154/0.225 ms`。契约见 ADR-0046，实测见 `docs/benchmarks/m4d2-sweep-loft.md`。

**M4d-3（2026-11-29，NURBS 面片打通）**：`dba8434` 截面类型、`5406068` 点反向投影与 uv 约束、`0e5b49d` 装配、`d4d881a` 细分、`ae1de2a` 体积与质量特性、`76c6329` 圆弧截面实体、`cde8a83` 圆角与凹截面夹具，加本文档提交。Debug 分道：`*curved_profile*` 6、`*nurbs projection*` 9、`*nurbs assemble*` 6、`*nurbs tessellate*` 3、`*nurbs measure*` 4 全绿。基准：六棱柱装配 0.67 ms、细分 0.81 ms、体积 0.55 ms（相对误差 2.0e-12）；弧壁胶囊体积约 3.4 s（9.3e-13）。范围外：NURBS 生成器、周期参数域、NURBS 曲线截面边界、NURBS 实体修复，留 M4d-4/M4d-5。

**M4d-4（2026-11-30，NURBS 曲线截面边界）**：`e924880` 修正 pcurve 采样（每轮二分全部超差区间，上限 16384，避免紧容差下预算耗在曲线前段）、`d5dc05b` 新增 `include/geom/brep/curved_section.hpp` 与同步夹具/测试，加本文档提交。截面段可携带精确 `NurbsCurve`（面积积分 Green 项仍解析），装配器的 `curve_spans` 让端盖与侧壁焊到同一条 NURBS 边（焊接后定向为 `v0→v1`，共享边任一方向相等即可，否则 `shared edge curve mismatch`），`extrude_curved_profile`/`loft_curved_sections` 把每段规范化为 `[0,1]` 定义域的精确 NURBS 曲线（直线 1 次、圆弧有理二次链、NURBS 节点仿射归一）并生成张量侧壁片与反向底盖。Debug 分道：`*nurbs profile*` 13 用例/69 断言、`*nurbs*,*curved_profile*,*volume*` 110/1540；全量 Release（门禁）1,296 用例/686,369 断言、0 失败、0 跳过、退出 0（827.7 s）。基准：泪滴棱柱 h=3、tol `1e-7` 装配 `496.688/517.247/675.160 ms`、体积 `1,425.958/1,477.206/1,868.691 ms`，体积 `12.698388638812` 对解析值 `12.698388980385`（`2.7e-8`，pcurve 弦采样残差；`1e-9` 可到 `2.4e-9` 但每次约 60 s）。范围外：这些实体的细分与质量属性（度 ≥2 的 NURBS 边仍 `unsupported`）、单一闭合 NURBS 曲线截面、异权重放样、布尔，留 M4d-5 或后续里程碑。契约见 ADR-0048，实测见 `docs/benchmarks/m4d4-nurbs-sections.md`。

**M4d-4.5（2026-12-01，NURBS 边细分与质量属性）**：`34817b0` 抽出共享弦采样 `include/geom/brep/detail/nurbs_chord_sampling.hpp`（每轮二分全部超差区间，pcurve 用 `max_samples = 16384`、细分用 4096），`b0aad1e` 让 `assemble_curved_sample_curve` 改道该采样器，`f2011d9` 新增度 ≥2 NURBS 边的细分分支并把修剪环点吸附到自身矩形参数线（否则一 ulp 的投影误差会生成零高细条行、长弦无法收敛直到预算打满 80 万三角形），`8d5f995` 新增质量属性的环点吸附与端盖外法向约定（底盖翻转平面 + 反向绕环，平面积分据此得到正的绕环面积），加本文档提交。Debug 分道：`nurbs chord sampling:*` 9 用例/26 断言、`*nurbs*,*tessellate*,*curved_profile*` 108/10,113、`*nurbs*,*curved_profile*,*volume*,*tessellate*,*mass*` 163/11,129；全量 Release（门禁）1,307 用例/687,812 断言、0 失败、0 跳过、退出 0。基准新增细分列（deflection `1e-3`，508 三角形/256 顶点且断言水密）：装配 `497.018/553.102/663.125 ms`、体积 `1,551.503/1,687.296/2,474.992 ms`、细分 `47.436/63.193/70.134 ms`；`mass_properties` 与 `curved_solid_volume` 相对差 `1.1e-8`、形心 `z = 1.5`。范围外：任意修剪的 NURBS 面仍 `unsupported`，布尔留 M4d-5。设计与计划见 `docs/superpowers/specs/2026-12-01-m4d4.5-nurbs-edge-tessellation-design.md` 与 `docs/superpowers/plans/2026-12-01-m4d4.5-nurbs-edge-tessellation.md`。
**M4d-5a（2026-12-01，NURBS 操作数 × 平面刀具）**：分支 `sdd/m4d5a`，提交 `cdc7f1e`（测试）、`1ac0659`（操作数门禁）、`329d2a9`（切割链曲线载荷）、`ae6b2fd`（稳健性）、`47a6732`（保持 pcurve 连续性检查严格），文档提交记录本里程碑。Debug 证据：`nurbs boolean:*` 8 用例/62 断言、`curved boolean: torus*` 与 NURBS 门禁回归 11/244、QA 语料 143 断言、`face_loops_uv` 13 断言全部 0 失败；Release 基准见 `docs/benchmarks/m4d5-nurbs-booleans.md`：装配 `2,869.749/3,098.937/3,447.730 ms`、体积 `1,680.507/1,787.143/1,877.014 ms`，`6.349190188867` 对 `6.349194490192`（`6.8e-7`）。完整 Release 门禁 `1,315 用例 / 687,875 断言，0 失败、0 跳过，exit 0`。范围保留：曲面刀具、NURBS×NURBS、闭合链与结果面非矩形修剪的细分留给 M4d-5b。设计与计划见 `docs/superpowers/specs/2026-12-01-m4d5a-nurbs-plane-cuts-design.md` 与 `docs/superpowers/plans/2026-12-01-m4d5a-nurbs-plane-cuts.md`。

**M4d-5b（2026-12-05）：NURBS 操作数 × 圆柱刀。**分支 `sdd/m4d5b`（基线 `3022838`），收尾提交 `47b55c5`（体积去参考点、交界 uv 规范化、pcurve 端点重解）、`184d84b`（平面面按圆弧精确读面积，体积读者 opt-in）、`fad2fc1`（平面 pcurve 细分 `tolerance/8`）、`a13b2dd`（Neumaier 补偿求和）、`1ea2d41`（清理）。关键数据：切割恒等式 `2.05e-12`、并集恒等式 `6.11e-11`、平面半体相对误差 `2.79e-07`、QA-16 球冠 `5.6e-14`；Debug 证据 `nurbs cylinder boolean:*` 10 例 / 109 断言、`nurbs boolean:*` 8 例 / 62 断言；Release 门禁 `1,326 例 / 687,957 断言，0 失败`。基准（`docs/benchmarks/m4d5-nurbs-booleans.md`）：圆柱行装配 `7,925.073/8,142.123/8,426.226 ms`、体积 `649.338/677.311/811.390 ms`；平面行装配中位 `6,644.853 ms`（比 M4d-5a 的 3,099 ms 慢 2.1 倍，原因是平面 pcurve 加密到 `tolerance/8`）。范围限制：锥 / 球 / 环刀、NURBS × NURBS、闭合切链仍拒绝，属 M4d-5c。

**M4d-5c（2026-12-05，NURBS 操作数 × 圆锥刀）**：`curved_boolean_operand_is_plane_cylinder_or_cone` 把整锥刀具纳入放行集（消息改为 `boolean_solid_curved: NURBS operands need a plane, cylinder or cone operand`），翻转片元改走与球相同的分支（保留 chart、反向曲线跨度、置 `reversed`）。切割恒等式 `6.4e-06`、并集恒等式 `8.1e-05`，与圆柱 lane 的 `2.1e-12` / `6.1e-11` 的差距由 M4d-5e 消除；结果面的非矩形修剪仍被 `tessellate` / `mass_properties` 拒绝，量测走 `curved_solid_volume`，容差窗口 `{1e-5}`（`1e-4` 以 `result touches itself along an edge` 拒绝）。分支 `sdd/m4d5b`。设计与计划见 `docs/superpowers/specs/2026-12-05-m4d5c-curved-cutter-completion-design.md` 与 `docs/superpowers/plans/2026-12-05-m4d5c-cone-cutters.md`。

**M4d-5d（2026-12-06，锥切残差的结论）**：里程碑以结论加记录边界关闭，不改产品代码。诊断否定了 trace 密度与读取容差两条假说（迹线 22→80,958 点只把体积动了 ~3.5e-05 绝对量，读取容差 `{1e-5,1e-6,1e-7}` 给出逐位相同的体积，强制平面 `tolerance/8` 也无变化），把 `8.11e-05` 定位到锥从不触及的平面端盖：两个体的终点多边形对该面各有一套（交点体 1,748 点 vs 差集体 444 点），弓高面积偏差不抵消，而圆柱 lane 因两侧重采样同一组边可抵消到 `2e-12`。同时定位 `curved_boolean_chain_curve` 把开放段闭合成一条弦的 bug（已验证、随整个实验回退，应与 mesher 一起落地）。修剪曲面 mesher 按设计 D2 推迟到自有里程碑：通用修剪路径在锥切泪滴壁上耗尽细化预算与 2M 三角形上限，需要初始三角化质量/域预细分/切边一致性的设计，而不是在扇起点上加补丁。`1e-4` 窗口的 `edge is used once` 判定为非流形 trace 而非 snapping 容差（`weld` 6.4e-3 远大于迹线弦高 `2.5e-05`），窗口保持 `{1e-5}`。计划见 `docs/superpowers/plans/2026-12-06-m4d5d-cone-cut-residuals.md`。

**M4d-5e（2026-12-06，pcurve 采用）**：`CurvedAssembledFace` 新增与 `curve_spans` 平行的 `pcurve_spans`，布尔驱动用 `face_uv_coedge_run` 读回操作数 coedge 的存储 pcurve，按边几何（接受反向 span 曲线）与段角点匹配，装配第 6 步逐点照抄（焊点校验 `max(8*tolerance, 1e-12)` 失败才退回采样）；反转、规范化与翻面（含平面重投影的周期性 u 滚动）都同步搬运。根因是装配在 `weld = max(64*tolerance, 1e-9*scale)` 上收敛，与操作数创建容差不一致，因此改采样规则或加密都是死路。锥 lane 两条恒等式由 `6.3873e-06 / 6.35465e-06` 收紧到 `1e-9` 并保留，辅以跨体逐点 pcurve 相等测试（盖 731/1025、壁 257/263、锥切链 673 点）。全量 Release `1,330 例 / 688,177 断言，0 失败`；分支 `sdd/m4d5b`。契约见 ADR-0048 `### Pcurve sharing`，计划见 `docs/superpowers/plans/2026-12-06-m4d5e-pcurve-consistency.md`。

---

## 17. 附录

### A. 目录结构

```
ai_geometry/
├── CMakeLists.txt
├── cmake/                     # 安装导出、presets、编译器检查
├── include/geom/
│   ├── core/                  # config, result, error, handle, arena, span, meta
│   ├── numeric/               # traits, interval/affine, predicates2/3, exact, sos
│   ├── primitives/            # point, vector, box, segment, ray, plane, triangle, ...
│   ├── curves/                # line, arc, ellipse, nurbs_curve, bezier_curve
│   ├── surfaces/              # plane, cylinder, cone, sphere, torus, nurbs_surface, bezier_patch
│   ├── transform/             # affine, frame, quaternion
│   ├── index/                 # bvh, kdtree, rtree, grid
│   ├── cgeom/                 # hull, triangulation, polygon boolean, arrangement, mesh
│   ├── brep/                  # topology, euler, model, ssi, boolean, blend, tessellate, heal, massprops
│   ├── algo/                  # mesh_boolean, sdf, voxelize, offset
│   ├── query/                 # nearest, raycast, overlap
│   ├── io/                    # stl, obj, ply, gltf
│   ├── capi/                  # C ABI
│   ├── adapters/              # eigen, python
│   └── experimental/
├── src/                       # 编译单元（显式实例化、算法实现）
├── tests/
│   ├── unit/  property/  metamorphic/  oracle/  corpus/
│   ├── corpus/degenerate/     # 计算几何退化
│   └── corpus/cad/            # 相切/重合/容差链/多壳
├── bench/
├── fuzz/
├── tools/                     # check_layers, alloc_counter, corpus_minimizer
├── docs/
│   ├── architecture/          # 本文档
│   ├── adr/
│   └── user-guide/
└── examples/
```

### B. 术语表

| 术语 | 含义 |
| --- | --- |
| 过滤谓词 | 带静态误差界的快速浮点判定，符号可信则直接返回 |
| 自适应精确 | 按需扩展精度的展开式算术，只求符号 |
| SoS | Simulation of Simplicity，符号扰动打破退化平局 |
| 规则化布尔 | 输出为闭集，零面积/零体积部分被吸收 |
| arrangement | 由边、顶点、面构成的平面细分（DCEL 表示） |
| winding number | 点相对多边形的环绕数，决定内外 |
| halfedge | 半边，每个无向边拆为两条有向半边，O(1) 邻接遍历 |
| D0/D1/D2 | 确定性等级：逐位一致 / 拓扑一致 / 几何等价 |
| 水密射线求交 | 保证相邻三角形共享边处不漏检/不重复的浮点一致求交 |
| B-rep | 边界表示：用「面（曲面 + 环）/ 边 / 顶点」描述实体，CAD 内核的标准表示 |
| coedge | 半边（有向边）在 B-rep 中的称谓：携带所在环、朝向与 pcurve |
| pcurve | 曲线在某个面参数域中的 2D 表示，用于面上求交、裁剪与网格化 |
| 容忍建模 | 实体带显式容差的建模范式（Parasolid/ACIS 系）；容差是一等数据，不是全局 epsilon |
| SSI | Surface–Surface Intersection，曲面-曲面求交 |
| Bézier clipping | 用 Bézier 控制多边形/区间裁剪参数域的细分求交技术 |
| Euler 算子 | 保持欧拉-庞加莱不变量的原子拓扑修改（MEV/MEF/KEF…） |
| 欧拉-庞加莱公式 | `V − E + F − (L − F) = 2(S − H)`，B-rep 有效性校验的基准 |
| 网格化 / 弦高 | 用三角网逼近 B-rep；偏差由弦高（deflection）与角度容差控制 |
| 双树遍历 | 两个 BVH 同步下降求候选对（宽相位）的遍历技术 |

### C. 与主流库的定位对比

| 维度 | GeomCore | CGAL | Boost.Geometry | Clipper2 | Manifold | OpenCASCADE |
| --- | --- | --- | --- | --- | --- | --- |
| 定位 | 通用计算几何 + CAD 曲面内核 | 算法大全、精确几何 | 2D 泛型几何 | 2D 整数裁剪 | 网格布尔 | B-rep 内核 + 建模 |
| 强制依赖 | 无 | Boost（+GMP 可选） | Boost | 无 | 无（TBB 可选） | 自带；可选 TBB/FreeType |
| 精度模型 | 分层过滤 + 容忍 B-rep | 精确内核（EPICK/EPECK） | 重缩放 | 整数坐标 | 浮点 + 鲁棒构造 | 浮点 + 容忍建模 |
| B-rep 曲面内核 | 是（M2–M4） | 无完整 B-rep（有 Nef/多面体） | 否 | 否 | 否 | 是（标杆） |
| 3D 网格布尔 | 是（M4） | 有（接口重） | 否 | 否 | 是（标杆） | 有（网格化后） |
| 编译成本 | 低（分层 + 显式实例化） | 高 | 低–中 | 低 | 低 | 高 |
| 许可 | Apache-2.0（建议） | GPL/LGPL 混合 | BSL-1.0 | BSL-1.0 | Apache-2.0 | LGPL-2.1 + 例外 |

定位目标：**CGAL 常用计算几何的 80% + OCCT 级 B-rep 常用建模能力 + Manifold 级网格布尔 + Clipper2 级 2D 吞吐**，同时保持零强制依赖与低编译成本。

### D. ADR 索引

| ADR | 决策 | 状态 |
| --- | --- | --- |
| 001 | 单向 8 层分层，依赖由工具强制 | 提议 |
| 002 | 图元标量/维度泛型，精度内核仅在算法入口注入（否决 CGAL 式全参数化） | 提议 |
| 003 | 谓词分层：过滤 → 自适应 → 精确；符号精确、量值近似 | 提议 |
| 004 | 无全局 epsilon；容差显式并按尺度归一化 | 提议 |
| 005 | 拓扑用 32 位代际 handle；批量用 SoA 视图 | 提议 |
| 006 | 查询路径零分配、零虚函数、零异常 | 提议 |
| 007 | 核心零强制依赖；可选后端用编译开关隔离 | 提议 |
| 008 | 错误模型 `Result<T, Error>` + 可配置异常模式 | 提议 |
| 009 | 确定性分级 D0/D1/D2；并行必须显式选择且结果与线程数无关 | 提议 |
| 010 | 仅 C API 承诺 ABI 稳定 | 提议 |
| 011 | ~~首版不做 B-rep/NURBS~~ → 已被 ADR-013–019 取代（主战场调整） | 废弃 |
| 012 | 2D 布尔基于 arrangement + winding，否决 Vatti/Greiner–Hormann | 提议 |
| 013 | L5 更名为「建模内核与组合算法」：B-rep 与网格算法同层、互不依赖，经网格化契约交互 | 提议 |
| 014 | 容忍建模：每实体容差 + 精确谓词分层；容差显式传播并校验 | 提议 |
| 015 | 曲面求交：细分 + 区间认证 + 容差交付；不做全局精确有理 SSI | 提议 |
| 016 | NURBS 为统一后备表示，解析曲面保留类型身份与闭式快速路径 | 提议 |
| 017 | 网格化是 B-rep 与网格世界的唯一契约（水密 / 偏差 / 共享边采样） | 提议 |
| 018 | 内核只提供建模算子；特征树/历史、STEP/IGES、装配约束不做 | 提议 |
| 019 | B-rep 存储：扁平数组 + 代际 handle + arena 几何 + 属性稀疏表 | 提议 |
| 020 | M1b arrangement/三角剖分取舍：桥接+耳切、x 排序宽相位、`input_pairs` 自交判定 | 接受 |

### E. 需产品侧确认的决策（不阻塞架构）

1. **许可**：文档按 Apache-2.0 设计（便于商业集成）；若需 GPL 兼容或双许可，需在 M0 前确定。
2. **特征树边界**：内核只提供无历史的建模算子（ADR-018）。参数化历史若要做，放应用层还是内核新增历史层？直接决定 `Solid` 是否携带操作记录。
3. **STEP/IGES 适配器**：内核不解析（§1.3）。若首年需要交换能力，应单独立项（解析器 + 单位/容差映射），不并入内核工期。
4. **精确后端形态**：默认仅编译期可选；若线上需要运行时动态切换精度，需要额外设计 ABI 与性能隔离。
5. **容忍建模作为对外契约**：是否把「B-rep 容差语义」写进产品承诺（A6）。若坚持逐位精确，需重估 SSI 与布尔的技术路线（成本数量级上升）。

---

*本文档只描述架构与决策，不含实现代码；任何实现必须遵循本文件的分层与契约，偏离需通过 ADR 记录并经架构评审。*
