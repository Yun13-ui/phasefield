# phasefield — S0 结构层：相场囊泡 + 营养场

一个 3D 相场（Allen–Cahn）细胞/囊泡模型，目标是让"细胞"自己长到**有限尺寸**并停住，
而不是撑满整个盒子或者立刻消失。

## 模型

```
dφ/dt = M [ κ∇²φ − (φ³ − φ) ] + λ (c − c_th) (1 − φ²)
dc/dt = D∇²c − γ · s(φ) · c + k_src (c0 − c)
```

- `φ`：序参量，+1 内部 / −1 外部，界面宽 `w = sqrt(2κ)`
- `s(φ) = 0.75 Σ (1 − φ²)²`：只在**膜上**消耗营养（不是整个体积）
- `c`：营养浓度，Dirichlet 边界 `c = c0`（盒子是营养浴）

### 解析判据

球对称界面的速度（平直极限）：

```
v/M = λ [ c_if(R) − c_th ] − 2κ/R,     c_if(R) = c0 / (1 + a·R)
```

令 `L(R) = λ R (c0/(1+aR) − c_th)`，则 `sign(v) = sign(L(R) − 2κ)`。
`L(R)` 在 `aR = sqrt(c0/c_th) − 1` 处取极大值，因此：

> **稳定有限尺寸解存在的充要条件：`λ / (a·κ) > 18.45`**（c0=1, c_th=0.45）

- 低于阈值 → v(R) 单调，只有一个**不稳定**零点 → 必撑满盒子
- 高于阈值 → 两个零点：小的是不稳定 R1，大的是**稳定 R2**

其中有效 `a ≈ 0.57 · γ·sqrt(2κ)/D`（0.57 是离散化的修正因子，由冻结 φ 的
数值实验标定：实测 a_eff = 0.069，名义 γ/D = 0.061）。

## 构建与运行

```bash
make
./pf run --N 64 --nf 1 --ticks 40000 --every 2000 \
         --nseed 1 --radius 8 --jitter 0 --rng 1 \
         --dt 0.005 --M 1.0 --kappa 2.0 --lam 3.0 --cth 0.45 \
         --D 40 --gamma 2.76 --ksrc 0 --Km 0 --c0 1.0 \
         --mincells 50 --maxkept 2 --csv out.csv --parts parts.csv
```

扫描参数：

```bash
./pf scan --param kappa --values 1,2,4 [其余同上]
```

### 参数说明

| 参数 | 默认 | 含义 |
|---|---|---|
| `N` | 64 | 内部格数（盒子边长） |
| `nf` | 4 | φ 场数量（1 = 单囊泡，4 = 多细胞） |
| `kappa` | 2.0 | 界面能；界面宽 = sqrt(2κ) |
| `lam` | 1.5 | 营养驱动的强度 |
| `cth` | 0.45 | 阈值浓度 |
| `D` | 1.0 | 营养扩散系数 |
| `gamma` | 0.15 | 膜面消耗速率 |
| `dt` | 0.05 | 时间步（营养场会自动子循环保证 CFL） |

**CFL**：营养场显式扩散要求 `dt·6D < 0.4`。代码会自动把 c 的更新拆成
`nsub = ceil(dt·6D/0.35)` 个子步，所以 `dt` 可以按 φ 的需求给，不必被 D 拖累。

## 输出

主 CSV：`sweep_id,param,value,tick,vf,cmean,cmin,cmax,cif,ncomp,nkept,kept_cells,mean_rg`

- `vf`：体积分数（= 占据格数 / N³）
- `cif`：界面处营养浓度
- `ncomp` / `kept_cells`：连通块数量与总格数
- `mean_rg`：回转半径（尺寸读数）

粒子 CSV：`sweep_id,param,value,tick,rank,cells,rg,cx,cy,cz,I1,I2,I3,bx,by,bz,surface,c_in,c_mem`

## 自动化扫描

`.github/workflows/sweep.yml` 会在 GitHub Actions 上跑一个
`lam × gamma × seedR` 的矩阵（公开仓库的 runner 是 4 核 16 GB，免费且不限分钟）。
推送到 `main` 即触发，也可以手动 `workflow_dispatch` 指定 `ticks` 和 `N`。
最后会有一个 `collect` job 把所有 CSV 合并成 `merged.csv` 并打印每个配置的终态。

## 下一层：alife（硅基池塘）

`alife/` 是独立的一层，**不依赖这里的 C 代码**：纯 Node、零依赖。
它把"一个球"换成"一群会复制、会突变、会死的个体"，问的是
**没有适应度函数的情况下，种群会不会自己分化成不同类型**。

结论：会。两种资源分别从左右供给，左半边演化出 A 特化者（alphaA 0.51→0.59），
右半边演化出 B 特化者（alphaB 0.51→0.57），中间一条低资源空白带把两个亚种群隔开。

先看 [ALIFE.md](ALIFE.md)（人话版），代码在 `alife/`。

## 已知问题 / 待验证

- 之前在手机上（8 核 ARM）测出约 150 Mcell-updates/s；192³ 跑 15000 tick 要 11 分钟。
- 之前所有 `D=40, dt=0.005` 的实验都违反 CFL（`dt·6D = 1.2`），c 场冲到 1e180，
  **那批结论（速度曲线单调、R=10 近似稳态）全部不可信**。子循环修复后需要重测。
- 投影式体积约束（`vcon`）已废弃：均匀位移会抬高空相、最终淹没整个盒子。
  现在用的是比例惩罚 `etaf = eta_tau·(vsum − v0)`，只在界面 `(1−φ²)` 处作用。