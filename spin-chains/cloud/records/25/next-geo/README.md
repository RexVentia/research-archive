# 复算说明

`reflection.md` 证明有限尺寸局域误差界、其短时首个非零系数以及真实原倾角排序的奇偶格有限尺寸偏差。`jet.py` 以精确有理数独立做 45 组全单格密度 jet、75 组偶格和 60 组奇格占据导数验证。`echo.py` 给出上侧有理数；例如运行 `python -c 'from echo import *; print(float(product_bound(180,27,200,F(1,2))))'`。

本目录相对路径 `next-distance/`、`shortpaper-d15/`、`next-time/`、`next-shell/`、`new-round/entropy/` 来自旧包 Arrival_and_Order_Evidence.zip，直接解压到此目录即可。另保留同级 `../next-certs/continuation/` 当轮完整代码与 `../next-certs/` 的旧证据树，供两个 `merge`/`signed` 脚本调用。需要 Python 3、NumPy、SciPy、SymPy。浮点仅用于候选系数，旧 MPS 节点采用旧证书列明的 binary64 误差模型；向外区间、时间插值的残差与判号均可用整数/有理数核验。

`node.py` 组合开链 qubit 保真包络与局域 trace 误差；旧轨迹可将第 20、21、22 格同时为负的窗口放宽至 \([86.481,86.519]\)，`triple.csv` 记录两端外界。

`finer.py` 和 `extend.py` 先在旧 1/16 网格上交 4,6,8,10 阶时间插值的 y、D 区间。`amplitudes.py` 以 \(p\) 的有限体积能量矩包住 \(\langle\Psi(t_i),\Psi(t_j)\rangle\) 两副本的复数值。`gram_cert.py` 对 \(P\) 取局域单态检测投影、\(\|P\Psi(t_i)\|=\sqrt{D(t_i)}\)。令 \(\eta^2=\|\Psi(t)-\sum a_i\Psi(t_i)\|^2\) 由上述 Gram 核给有理数上界。于是 \(\|P\Psi(t)\|\le\sum |a_i|\sqrt{D(t_i)}+\eta\)；把一个已测节点当重建目标，给包含未知时刻的同一式，可反解未知 \(\|P\Psi(t)\|\) 的下界。投影范数在邻近时刻变化至多 \(\sqrt{2p(1-p)}\,|\delta t|\)，因此每个中点估计扩展到整闭胞。`merge_more.py` 与另一条 8 节点的空间单格、双复制密度插值证书逐项取交，生成 `combined_prefix.csv`。

`hermitian.py` 进一步校准密度外推误差。令 \(V\) 的列为目标和选中时刻的纯态，\(G=V^*V\)，\(D=\operatorname{diag}(1,-w_1,\dots,-w_n)\)，则未知测量读数的线性组合由 \(V D V^*\) 控制。数值谱分解仅提议两个因子 \(L_+,L_-\)，量化为有理复数后精确算出 \(C_\pm=L_\pm L_\pm^*\)。若 \(E=D-C_++C_-\) 的最大绝对行和为 \(r\)，则 \(\pm V D V^*\le V C_\pm V^*+rVV^*\)。因此任意投影的误差两侧可分别由 \(\operatorname{Tr}(C_\pm G)+(n+1)r\) 包住。`run_signed.py` 把此改进与前述 Gram 桥及原时刻读数取交，在 1/256 宽的时间胞复算。`signed_prefix.csv` 与 `combined_prefix.csv` 以及同级 `../next-certs/continuation/first_new_*.csv` 和既有起始证书相接，得 d=20..25 依次首次严格反转均晚于 60.1875、65.09375、69.625、74.140625、78.65625、81.21484375。小数均精确终止。

完整新增数值顺序可执行 `OPENBLAS_NUM_THREADS=1 python merge_more.py` 和 `OPENBLAS_NUM_THREADS=1 python run_signed.py`。`range_gram.py` 仅单独检查投影幅度桥，相关逻辑不作为合并证明的必要依赖。新持续负窗可调用 `node` 模块的 `node(d,F(173,2),F(19,1000),750)`。
