# 调用约定

运行环境为 Python 3.11+，建议 3.12。以下命令以技能目录为起点，替换解释器与工作目录。请使用已安装 scripts/requirements.txt 中各项依赖的 Python 解释器。

```text
python -B scripts/demo.py <新建示例目录> --run
python -B scripts/verify.py
python -B scripts/experiment.py inspect <表格> <底图> <栅格>
python -B scripts/experiment.py run <原始配置路径> <新结果目录>
```

demo 生成五组可运行配置和合成数据，去掉 --run 仅生成输入。verify 在临时目录验证五条路径、PySAL 对照估计、显式虚拟变量与异常输入。inspect 默认查看首工作表或默认图层。多图层、特殊编码文件先用 geopandas.list_layers、pandas.ExcelFile 或带编码的读取方式核对。

## JSON 配置

可用绝对路径，Windows 建议用正斜杠。相对路径基于配置所在文件夹。首选用户实际字段，不要假定这些示例列名。

### 平衡面板加底图
```json
{"table":"panel.csv","vector":"zones.gpkg","layer":"zones","id":"code","vector_id":"code","time":"year","effects":"twoway","y":"y","x":["x","z"],"weights":[{"kind":"rook"},{"kind":"queen"}],"seed":122,"permutations":999,"alpha":0.05,"lisa":true}
```
表支持 CSV、TSV、XLSX，选填 encoding（默认 utf-8-sig）或 sheet（零起序号或名称）。确保带前导零的编码在表格中存为文本。矢量为 GeoPackage、SHP、GeoJSON 等，保留 CRS 和伴随文件。可用 vector_id 映射到表 id。无 time 为截面，去掉 effects 或设 cross。面板 unit 表示地区固定，twoway 表示双向固定，默认 twoway。脚本不做自动平衡化。question 和 mechanism 可保存设计说明。

### 无底图的投影坐标面板
```json
{"table":"panel.csv","id":"code","time":"year","y":"y","x":["x","z"],"weights":[{"kind":"knn","k":4,"xy":["east","north"],"crs":"EPSG:3857"}]}
```
此投影仅供合成示例。经纬度指定真实源 crs 和适合研究区的 project 目标投影，禁止把经纬度直接声明成米。矢量 KNN 取投影后质心。坐标需跨期静态。等距离邻居注意检查实际边表。自定义有向网络用 {"kind":"edges","file":"edges.csv"}，三列 target,source,weight，表示行 target 接受列 source 的作用。权重为正，零权重边省略，无重复边、自环和空行。所有 W 均按行归一化。

### 矢量截面
```json
{"vector":"zones.gpkg","layer":"zones","id":"code","y":"y","x":["x","z"],"weights":[{"kind":"queen"}],"lisa":true}
```

### 栅格汇总至分区
```json
{"vector":"zones.gpkg","id":"code","y":"y","x":["x","z"],"rasters":[{"layers":{"y":"y.tif","x":{"file":"x.tif","band":1,"stat":"mean"},"z":"z.tif"}}],"weights":[{"kind":"rook"}]}
```
每层单独将分区几何转换到栅格 CRS，按 rasterio.mask 默认规则取像元，排除掩膜、NoData 和非有限值，应用波段 scale/offset。支持 mean、sum、median、min、max。各层独立有效范围，审核每区有效像元数、边界覆盖和面积偏差。sum 仅适用于可加总量。分区全空会停止。表格可补充其他列，同名字段避免冲突。多期设 time 并为每期定义 {"period":2018,"layers":{...}}，时期类型与表格一致。分区面积过大时先按块优化。

### 直接像元
```json
{"id":"pixel","y":"y","x":["x","z"],"rasters":[{"layers":{"y":"y.tif","x":"x.tif","z":"z.tif"}}],"weights":[{"kind":"grid"}]}
```
使用零起 行_列 编码、四邻接。每期取所有图层共同有效像元。跨期要求同一组有效单元。原始矩形最多 1500 格，其他入口最多 1500 个地区，这是稠密算法的实现保护。大图请优先按真实统计单元汇总或使用稀疏实现。

## 结果目录

- status.json 汇总六个回归的执行状态，complete 仍须检查 warnings。运行中断可留 incomplete，参数或输入错误也可能在目录创建前停止。返回码 2 可能是模型部分失败或命令行参数错误。
- config.json 为原配置副本。audit.json 记录原位置、源文件与脚本 SHA-256、依赖版本、ID 顺序、时期及栅格审计。复现请用原位置的配置或改写副本中的路径。
- analysis_data.csv、describe.csv、vif.csv 和面板 baseline_f.csv 为数据和基准诊断。comparison.csv 汇总各 W。report.html 为本地结果页。
- W01、W02 等按配置顺序保存 weights.csv、moran.csv、可选 lisa.csv、截面 lm.csv、models.csv、coefficients.csv、tests.csv、effects.csv、residuals.csv、residual_moran.csv、decision.json、warnings.json。模型失败时部分表可能没有对应行。
- CSV 是供程序读取的原始值，ID 按文本导入。含不可信字段的文件避免让电子表格应用自动解释公式。
