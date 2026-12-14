# 原倾角半线 XXX 链：移动壳层与较远格点的后验验证

距离从场点 d=0 起算。取 K=n₀+Σ(I−SWAP)/2，无量纲时间 θ，初态为激发概率分别为 p_A=1/2、p_B=1/4 的同向积态。Δ(ρ)=S(diag ρ)−S(ρ)（nat），G=Δ_A−Δ_B。定义壳层 S(θ)={d∈ℕ₀: √θ≤d+1/2≤2√θ}，及 m_d=detρ_{A,d}+|ρ_{B,d;01}|²−1/4。单格球面界给出 m_d>0 ⇒ G_d≤−2m_d。下文的壳层认证覆盖其中所有整数格点及给出的闭时间区间。符号为负是原始固定倾角下的反转见证。时间窗口只在报告的有限区间上成立。

## 数据与前向误差

`run_*.csv` 为从 θ100 到120 的归一化局部单比特读数及自重启以来的两类累计残差。`tube/run_*.csv` 为从 50、70、80、100 重启的四条不同精度轨迹，按四分之一时间记录。所有记录均在标准舍入到最近的 binary64 模型下生成并检查局部残差。熵、球帽、尾界和插值判定以有理算术向外重算。SVD 仅提供张量，精度不依赖其奇异值多准确，只要求存储张量通过独立的残差与 Gram 检验。证明复用 `next-certs/shortpaper-d15/README.md`、`next-certs/next-shell/method.md` 及 `next-geo/README.md` 中的正交扫、状态依赖分裂界与局部回波界。

每个物理时间步含 2(N−1) 个交换半门和 2 个场半门。下表按单个制备计。

|开始→结束|N|每单位时间步数|交换半门|场半门|最大键维 A/B|
|---|---:|---:|---:|---:|---:|
|100→120|114|50|226000|2000|78/64|
|80→90、90→100（各段）|114|42|94920|840|94/76|
|50→74|92|32|139776|1536|38/34|
|70→92|114|36|178992|1584|44/36|
|80→104|114|36|195264|1728|52/44|
|100→113|114|32|94016|832|58/46|

令 u=2⁻⁵³，γₖ=ku/(1−ku)。对长度 k 的复矩阵内积，用 4γ_{8k}‖A‖_F‖B‖_F 上界乘法误差。最高秩 94 的局部矩阵最大边长 188，4γ₁₅₀₄<6.69×10⁻¹³。Gram 计算以 3×10⁻¹² 为通过阈值，‖W‖²_F<95（由计算 Gram 与上式自洽解得），故精确 Gram 缺陷 <6.7×10⁻¹¹；精确极分解与原存储 W 的算符范数距离也低于此数。每个中心实际检查 ‖Y‖_F<1.01。形成局部双格块、重构、保留空间投影的各次 GEMM 舍入误差 <7×10⁻¹²（至多一个等距块有 Frobenius 范数近 √94）；两次等距修正总量 <1.5×10⁻¹⁰。长度至多 2×188² 的实平方和给出 Frobenius 读数相对误差 <10⁻¹¹，检查阈值采用保守上界。`repair*.py` 对丢弃与保留空间残差各加 1.2×10⁻⁹；`advance.py` 在最高秩78时取 7×10⁻¹⁰，此时 4γ₁₂₄₈<5.55×10⁻¹³，真实 Gram 缺陷 <4.7×10⁻¹¹。壳层四条重放最高输入秩58，沿用已验证的每门 3×10⁻¹⁰。每个残差再向上取至 10⁻¹³ 网格。每个单向扫的丢弃量按平方和开根，保留空间失配线性累加。每段另留 2×10⁻⁶ 覆盖场门、浮点求和、中心标量与辅助读数。半门指数使用 13 阶 Taylor 多项式，|dt|≤1/64，其解析余项小于 10⁻³⁶。记录 `maxerr` 可复核整数平方和开方的量级及末位外取整。归一化读数另给每个 y 与 |ρ₀₁| 绝对误差 10⁻⁶：在这里所需 d≤28；每步环境传播的三次以内 GEMM，对每个自旋支路用 Frobenius 范数界，乘 √94 转为迹范数，加上极修正后每格 <6×10⁻⁹。等距诱导的精确迹保持正映射收缩 Hermitian 迹范数。29 步后再计末端归一化（分母由中心范数界大于 0.8）仍在该读数余量内。

从 t₀ 至 t 的有限链态误差采用已验证起点误差+本段累计残差+2×10⁻⁶+`energy_strang(N,S,t−t₀,p,charge_constant(p))`。θ50 的 N72 快照可用原有限截断界比较 N92 或 N114 的精确初始轨迹；从较长链的旧 θ70–100 中心重启时，继续比较同一 N114 的有限精确轨迹。有限链→半线的单格迹距离 T 另以 `echo.product_bound(N,d,ceil(t),1/2)` 控制。p=1/2 同时上界两制备的源项。G 的外包加 4h(T)，m 的外包加 2T，各项均基于单格迹距离。旧误差中的远端截断只在实际比较所需的起点计入，不会在新终点重复当成全局误差。

## 从独立重放传递半径

`bridge_refined.py` 在同一 θ 比较两份数值纯态。用精确极分解解释中心以右的等距张量。为计算两态重叠，从末端向左传播矩阵 X↦Σ_s A_s X B_s†。两个等距行块给出双边收缩 ‖X‖op→≤‖X‖op。每次传播只含长度至多94的内积，4γ₇₅₂<3.35×10⁻¹³；‖A_s‖F、‖B_s‖F<10，计算中 ‖X‖F≤1.02√94，精确 ‖X‖op≤1。以归纳假设 ‖X̂−X‖op<10⁻⁷，‖A_s X̂‖F<10.01。对每个 s 的两次乘法误差各 <3.5×10⁻¹¹；加两端极修正、复加法与中间舍入，每格 <8×10⁻¹⁰。中心的两范数平方单独向上加 10⁻¹¹ 并检查 <1.0001。故 113 个尾部收缩、最后中心行其传播因子 <1.0001，含末次绝对值，总误差 <9.2×10⁻⁸。对两未归一化向量 v,w，选整体相位后的距离平方上界是 ‖v‖²_up+‖w‖²_up−2|〈v,w〉|_lo。此距离加到精化轨迹的有限链误差，就得到旧中心的替代初始半径。旧半径始终可取较小值。相位选择可沿严格幺正动力学传播，对局部态无影响。θ80→90 和 90→100 可依次应用这个独立比较。`bridge.csv` 用向上取整的起点半径供 `final_gap.py` 重放。

## 连续壳层核验

`cells.py` 将两副本等距球帽换算成每个四分之一时间节点的 m 区间；每节点下、上端先以 10⁻¹⁰ 网格向外取整。`enhance.py` 在较弱单元另试非等距节点序列，共用精确的二、四、六、八阶时间导数界 (<4,16,150,1968)。这些界由 `next-certs/next-shell/spectral.py` 的有限支撑中心矩及有理根隔离导出。每个 Lagrange 权在相邻节点内符号固定，按符号选择数值节点端点，加导数余项，分八段转 Bernstein 基取包络。只处理满足 4a≤(2d+1)²≤16b 的格点，保证在闭单元 [a,b] 内的换壳瞬间也有覆盖。`merge.py` 取独立证书每个小单元的最大下界，与旧的 `tight_tube.csv` 在 1/32 网格相接。`continuous.csv` 只保存从 247/16 开始连续通过的闭单元。各单元下界取正即可推出同时有 G<0；时间区间未向无穷外推。

`shell_*.csv`（不含 `nodes`）给几何时刻的两个壳层和 G 反转的辅助量。`near_parent.py` 在旧壳上选择不减映射、保持首尾，允许相对夹到旧壳的 floor(d/2) 移动一格；只用端点有理数动态规划求给定条件下的最大最小增益。此映射可以跳过旧壳的一些格点。

## 复算

文件布局为同级 `work24/`、`next-certs/`、`next-geo/`。后两目录来自前一轮证据包。Python 3.11+，NumPy、SciPy、SymPy 与单线程 binary64 BLAS。可以在不同硬件上从头重算；各机器应以自己的残差、快照与局部读数配套复核。`next-certs/continuation/continue_witness.py`、`next-distance/{check,fine,charge,energy}.py`、`shortpaper-d15/{decide,local_bounds,bell_sites}.py`、`next-shell/{verify,verify_refined,covariance,spectral,tube}.py` 与对应旧 CSV 是核心依赖。`next-geo/echo.py` 使用上一次证据包中的同级依赖，不应独立移动目录。

在保留原始 CSV 的新解压目录中运行。以下补出旧包未保留的 θ60、70、80、90 检查点。θ50 的两份 72 格精化中心随旧包提供。若需生成这两份中心，先执行旧包 `next-shell/method.md` 的 `sweep.py` 与 `refine.py` 命令。两种 pnum 各条命令可以并行。

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python next-certs/continuation/restart.py 1 114 60 48 100
python next-certs/continuation/restart.py 2 114 60 58 100
python work24/advance.py 1 114 50 64 120
python work24/advance.py 2 114 50 78 120
python work24/repair_early.py 1 114 42 76 90
python work24/repair_early.py 2 114 42 94 90
python work24/repair.py 1 114 42 76 100
python work24/repair.py 2 114 42 94 100
python work24/bridge_refined.py
python work24/tube/replay.py 1 92 32 34 74
python work24/tube/replay.py 2 92 32 38 74
python work24/tube/short_patch.py 1 114 36 36 70 92
python work24/tube/short_patch.py 2 114 36 44 70 92
python work24/tube/short_patch.py 1 114 36 44 80 104
python work24/tube/short_patch.py 2 114 36 52 80 104
python work24/tube/short_patch.py 1 114 32 46 100 113
python work24/tube/short_patch.py 2 114 32 58 100 113
```

重放数值记录只需要以下计算。若中间快照省略，几何时刻的脚本会读 `shell_nodes_*.csv` 代替对应快照收缩；持续时间判断直接用 CSV。重查混合重叠则须运行对应数据生成命令或提供成对快照。

```sh
python -m compileall -q work24
python work24/shell.py 60 70 80 90 100 110 120
python work24/near_parent.py
for args in '50 92 32 38 34' '70 114 36 44 36' '80 114 36 52 44' '100 114 32 58 46'; do
    python work24/tube/cells.py $args
    python work24/tube/enhance.py $args
done
python work24/tube/merge.py
python work24/latecheck.py 100.5 120 96 24,25 initial_gap.csv
```

从 θ110 到 115，另从已经认证的 N114 中心直接重跑 200 个时间步，共 45200 个交换半门、400 个场半门；每 0.1 记录一次。最大秩 118/96。此处 k≤236，4γ₁₈₈₈<8.39×10⁻¹³，精确 Gram 缺陷 <3.01×10⁻¹²+119·8.39×10⁻¹³<1.04×10⁻¹⁰。两次极修正总量 <2.2×10⁻¹⁰；各结构化重构乘积误差 <10⁻¹¹，平方和 Frobenius 相对舍入 <2×10⁻¹¹。门后两类残差各加 1.6×10⁻⁹。局部读数的实际乘法 k≤118，4γ₉₄₄<4.20×10⁻¹³；每支路 ‖W_s‖F<11，把两次矩阵乘法的 Frobenius 误差转迹范数再加极修正，每格仍 <6×10⁻⁹。采用读数绝对误差 10⁻⁶。该局部时间细网以 θ110 之前的有限态误差为起点。

```sh
python work24/sprint.py 1 114 40 96 115
python work24/sprint.py 2 114 40 118 115
python work24/sprint_gap.py all 24,25 128 sprint_scan.csv 0
```

## d=24 的主见证与独立分裂引理

`split_note.md` 给出对称扫描的三次右对数导数缺陷局限于边界的证明，并用有理数枚举所有 4–7 阶连通对易子路径的上界。完整证明依赖旧包 `next-certs/next-distance/conserved-charge.md` 中的 [K,Q]=0，数值通过 `charge.py` 的有限矩阵检验与同文的全 N 归纳。计算 d=24 的主结论只需要本轮 78/64 轨迹及此界。θ=217/2,115,118 的点判定分别见 `sharp_targets.csv`，闭时间窗口的四组判定见 `sharp_windows.csv`。下面的 `sharp_gap.py` 在整个给定闭窗口上分别对 A、B 的有限态半径加 Δθ/2（两者能量标准差均≤1/2），并在上端取单格体积回波界。

```sh
python work24/split_sharp.py
python work24/sharp_gap.py all 24,25 96 sharp_scan.csv
python work24/sharp_gap.py 108.5,111.5,112,114.5,115,118 24 360 sharp_targets.csv
python work24/sharp_gap.py 108.5,111.5,115,118 24 600 sharp_windows.csv 1/1024
```

`OPENBLAS_NUM_THREADS=1 python work24/check_sharp.py` 完全独立地用整数生成整个有序积及其逆的幂级数，在 N=2,…,7 上验证右对数导数的二次系数确实为 ±iC/8、三次系数为相应对易子。四个用于所有 N 的每锚点高阶有理上界依次为 731/768、1009/960、104771/92160、39143/32256。

`python work24/tube/last_sharp.py` 在同一 θ100–113 重放上使用新分裂界；随后运行 `python work24/tube/merge.py`。得到到 θ=1805/16 的连续壳层，整段 m≥0.0002513。θ120 的完整壳层 d=11,…,21 单独有 m≥0.01322213。两次高键维重放并直接比较中心所得 θ100 半径上界为 A 0.0446943205、B 0.0261579021，在原误差证明下都大于旧半径。`sharp_targets.csv` 采用新时间分裂引理，其见证独立于这两次桥接。
