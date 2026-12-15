# 空间计量实验室 · spatial-econometrics

**[在线阅读《空间计量模型原理与实验教程》](https://fangster-1.github.io/spatial-econometrics/)**

[模型选择与检验](https://fangster-1.github.io/spatial-econometrics/#choose) · [空间效应分解](https://fangster-1.github.io/spatial-econometrics/#impact) · [完整面板算例](https://fangster-1.github.io/spatial-econometrics/#example)

用于 Codex 的空间计量分析 Skill，也可以直接运行 Python 脚本。支持截面、平衡面板、矢量属性和 GeoTIFF 分区统计。适用于研究连续型因变量的空间关联、邻域影响和模型选择。

## 分析范围

- 按地区标识与年份核对样本，检查缺失、重复、空间参考和权重顺序。
- 构建 Queen、Rook、投影坐标 K 近邻和四邻接格网权重，或导入自定义有向边表。
- 计算分期全局 Moran’s I、可选局部 Moran’s I、VIF、截面 LM 和面板非空间基准 F 检验。
- 比较非空间基准、SLX、SAR、SEM、SDM 与 SDEM。用 LR 和 Wald 检验判断 SDM 能否简化为 SAR、SEM 或 SLX。
- 报告直接、间接和总效应及其区间，支持多个空间权重的敏感性分析。
- 输出 HTML、CSV 和 JSON，记录输入文件哈希、依赖版本、地区顺序和估计警告。

## 作为 Codex Skill 使用

将含有 `SKILL.md`、`agents/`、`references/` 和 `scripts/` 的目录复制到 `~/.codex/skills/spatial-econometrics/`。安装 Python 依赖后，可在新会话中使用下列提示，并替换实际文件、字段与研究问题。

```text
请使用 $spatial-econometrics 分析 panel.csv 和 zones.gpkg。
地区字段为 code，年份字段为 year，被解释变量为 y，核心解释变量为 x，控制变量为 z。
检查面板与边界匹配情况。采用双向固定效应，比较 Rook 和 Queen 权重，
解释 SDM 的三组简化检验、x 的影响分解及模型局限。请保留配置、审计和报告。
```

## 用 Python 复现实验

建议使用 Python 3.12。在包含 `SKILL.md` 的目录下运行以下命令。Windows PowerShell 使用 `.venv\Scripts\python.exe`，macOS 和 Linux 请将其替换为 `.venv/bin/python`。

```powershell
python -m venv .venv
.\.venv\Scripts\python.exe -m pip install -r scripts/requirements.txt
.\.venv\Scripts\python.exe -B scripts/verify.py
.\.venv\Scripts\python.exe -B scripts/demo.py ../spatial-demo --run
```

最后一条命令在上级目录生成五组模拟实验，包括面板加底图、坐标面板、矢量截面、栅格分区统计和小型像元格网。打开 `../spatial-demo/result-panel/report.html` 查阅面板结果。重复运行请使用新的输出目录。

## 使用自己的数据

在研究数据所在目录创建 UTF-8 编码的 JSON 配置。相对路径以配置文件所在目录为起点。

```json
{
  "table": "panel.csv",
  "vector": "zones.gpkg",
  "layer": "zones",
  "id": "code",
  "time": "year",
  "effects": "twoway",
  "y": "y",
  "x": ["x", "z"],
  "weights": [{"kind": "rook"}, {"kind": "queen"}],
  "permutations": 999,
  "seed": 122
}
```

```powershell
.\.venv\Scripts\python.exe -B scripts/experiment.py inspect ../data/panel.csv ../data/zones.gpkg
.\.venv\Scripts\python.exe -B scripts/experiment.py run ../data/config.json ../spatial-results
```

先检查 `status.json`、`audit.json` 和每个权重目录中的 `warnings.json`。状态为 `partial` 表示某些模型未能估计，`incomplete` 表示运行中断。

## 适用条件

内置估计采用静态线性高斯模型。面板需要跨期固定的权重矩阵与平衡样本，可选地区固定效应或双向固定效应。默认推断依赖独立同方差创新假设。空间相关和模型选择检验本身不能识别因果效应。

稠密实现限制为 1500 个空间单元，像元模式按原始矩形格数检查。大栅格可按有研究意义的区域汇总。随机效应、面板 LM、Hausman、动态面板、空间工具变量以及 SAC 和 GNS 需另选适用实现。

分析结果可能包含原始变量、地区编码和本地路径。请将研究数据与输出保存在代码仓库之外，分享前核对授权范围并脱敏。

- [Skill 工作流程](SKILL.md)
- [数据格式、配置与结果文件](references/interface.md)
- [估计方法与推断边界](references/inference.md)
