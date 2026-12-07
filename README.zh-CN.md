# Shulun Gao · 自适应甲烷扫描

**2026 年秋季 · URAP 本科研究**

我在**加州大学伯克利分校 BEST Lab** 完成这项研究，导师是 **Alice M. Agogino 教授**。[导师与实验室简介][best-lab] · [URAP 项目页][urap-project]

我为 PlumeScanner 开发了扫描路径规划和观测交付工具，再用等预算对照检查自适应扫描在什么条件下有收益。这里展示的是仿真结果和软件核验。

[English](README.md) · [贡献详情](docs/contributions.md) · [复算命令](docs/reproduce.md)

## 证据门控扫描在 30 个设置中有 9 个同时达到两条固定基线的改进门槛

我建立了配对开发对照，各策略共享首次全场扫描、估计器和 60 秒评分窗口。改进门槛同时以固定全场 P0 和固定走廊 P1 为参照。 [研究协议][development-report]

![按相对扫速、羽流宽度和情景展示开发比较。P3 有 9/30 个设置同时通过两条固定基线的门槛，P4 有 2/30。](docs/figures/development-gates.png)

P4 在 **2/30** 个设置同时通过两条门槛。固定走廊 P1 在 **30/30** 个设置的平均损失低于固定全场 P0。图中每格的数字是达到改善门槛的固定基线条数。 [复算和重画](docs/reproduce.md#recalculate-the-development-gate)

**自适应失利的条件。** 小羽流持续排放时，从最快到最慢的三档扫描中，P3 的地图损失分别比固定全扫高 **56.17%、50.66%、10.80%**，三档均达到预先设定的劣化门槛。 [公开配对开发表][development-data]

## 封存测试 · 证据门控聚焦对中、大羽流有效，对窄羽流变差

开发阶段结束后，我冻结了代码、配置和环境，再在封存种子 1000–1019 上运行 1,818 次仿真。评分脚本在读取任何封存分数之前提交，只做声明过的比较：每个自适应策略对固定全场扫描（P0），逐格配对 bootstrap 10,000 次，阈值为 P0 均值的 1%。[封存结果][heldout-report]

![封存结果，按扫描时间、羽流宽度和场景。P3 在 20 个中、大羽流设置中有 18 个降低误差，对窄羽流的持续和停排场景误差升高。](docs/figures/heldout-regime-map.png)

| 对固定全扫（P0） | 改善 | 未分辨 | 变差 |
| --- | ---: | ---: | ---: |
| P3 证据门控聚焦 | **19/30** | 6/30 | 5/30 |
| P4 加恢复预留 | **16/30** | 8/30 | 6/30 |

中、大羽流中，P3 在 **20 个设置里 18 个改善**，没有变差，误差变化 −29.0% 到 +0.2%。窄羽流的持续和停排场景在两档较快扫描下，P3 误差**高 39.5–62.0%**，恢复预留没有修复这一点。96 个因果回放全部通过。封存阶段只用 P0 作固定参考，所以不检验对固定走廊的开发门槛。[逐格表](evidence/heldout-summary.csv)

## 固定和自适应两种方案都确认了 7/12 个泄漏

我实现了根据第一扫已交付的读数选择第二扫的规划器。C3 的历史对照包含 12 个阳性、12 个阴性合成测试案例。 [C3 报告与发布记录][c3-report]

| 结果 | 固定两区域 F | 自适应两步 A |
| --- | ---: | ---: |
| 泄漏确认 | **7/12** | **7/12** |
| 误报 | 0/12 | 0/12 |
| READY 后受限平均确认延迟 | **7.912 s** | **9.067 s** |

未确认的阳性按 16 秒计入延迟。软件示例核对读数交付和扫描完成回执。 [运行 C3 示例](docs/reproduce.md#run-the-c3-active-sensing-demo)

## 未跟踪的风向漂移让一档仿真比较落入持平范围

控制器持续使用名义风，模拟风向偏移最高达 ±22.5°。下表比较同一扫速下的八组配对仿真。 [风向漂移试验][drift]

| 连续排放、中等羽流 | P3 / P0 平均在线地图损失［配对 95% 区间］ |
| --- | ---: |
| 无漂移 | **0.8597** [0.8582, 0.8611] |
| 有未跟踪漂移 | **1.0066** [1.0060, 1.0073] |

有漂移时，区间落在研究所用的探索性持平范围 0.99–1.01 内。 [敏感性设置和结果][drift]

## 单个合成场景中，信息增益前瞻增加了误差和决策用时

我在同一合成条件和种子下比较了两档信息增益搜索深度。下表用时是每次决策的计算墙钟。 [工程核验][p5-report]

| 策略 | 地图损失相对 P3 | 平均决策墙钟 |
| --- | ---: | ---: |
| 证据门控 P3 | 基准 | 0.214 s |
| P5 深度 1 | +16.33% | 2.122 s |
| P5 深度 2 | +16.88% | 9.006 s |

## STFC 两站公开档案 · MIRICO 封存段中跟随近期读数的规则保持优势

我用 STFC 两站固定开放光路档案，在各自的时钟和预算约束下回放扫描规则。Chilbolton 的 50 秒设置中，近期读数优先比固定轮巡降低重建误差 **6.34%**。MIRICO 探索性回放中，按开发段波动加权的固定调度比轮巡降低误差 **37.49%**。[公开数据、对照方法与区间](docs/archive-replays.md)

![两站开放光路回放。Chilbolton 的近期读数优先降低误差，MIRICO 的固定加权优于轮巡和 Whittle 指数。](docs/figures/archive-policy-effects.png)

OU 模型预测 Whittle 在 MIRICO 原档周期会有收益，回放中其均方误差比固定加权**高 14.22%**。共同复访规则在开发段减少了 WFIX 和 OU 贪心策略的迟访。MIRICO 封存段按冻结协议只运行一次，预设的 Whittle 对固定加权比较未分辨（误差 −5.27%，区间 −17.07% 至 +14.03%）；事后追加的探索性比较中，近期增强规则在 16 个设置里都比固定加权误差低。[OU 与覆盖约束](docs/archive-replays.md) · [重画图表](docs/reproduce.md#redraw-the-open-path-archive-comparison)

我还用一份公开红外录像核查了观测提取和排序。[公开视频抽样核验](docs/archive-replays.md#public-infrared-video-diagnostic)

## 我的公开提交与实验记录

PlumeScanner 的源码、测试、配置和研究文档副本在 [`PlumeScanner/`](PlumeScanner/)，对应我在实验室仓库 `shulun/adaptive-vs-fixed` 分支上的[提交 `9c1ce8c`](https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/tree/9c1ce8cfc361896df458514151653d94ecb4393f/PlumeScanner)。生成的运行结果留在本地；一份未发送的第三方邮件草稿没有收录。运行测试见 [`PlumeScanner/README.md`](PlumeScanner/README.md)。

两个未合并的 PlumeScanner 分支（C2 扫描顺序与 C3 两阶段感知；P5 信息增益）新增或改动的文件在 [`PlumeScanner-branches/`](PlumeScanner-branches/)。STFC 档案回放和 MIRICO 封存检验的分析代码在 [`analysis/`](analysis/)，那里列出数据 DOI 和校验和，原始档案不复制。

| 工作 | 公开提交 | 可核验的证据 |
| --- | --- | --- |
| 数值审计 | [`bba1653`][audit-commit] | [无效损失、配对和快照检查][audit-report] |
| 逐列路线规划 C2 | [`3c93923`][c2-commit] | [相同初始扫描和评分窗下的两套路线][c2-report] |
| 两步主动感知 C3 | [`2eed618`][c3-commit] | [交付读数、完成回执和历史对照][c3-report] |
| 已知源观测刷新 | [`acd8d60`][refresh-commit] | [复用读数与请求新扫描的条件][refresh-report] |
| 自适应与固定对照 | [`a5198d0`][development-commit] | [配对开发设计、固定基线和改进门槛][development-report] |
| 扫速与风向敏感性 | [`2d1e5df`][drift-commit] | [仪器时序代理、慢扫对照和风向漂移回放][drift] |
| 冻结与封存测试 | [`9c1ce8c`][heldout-commit] | [冻结记录、读分数前提交的评分脚本和逐格结果][heldout-report] |
| 信息增益原型 P5 | [`be30a5b`][p5-commit] | [单例误差、计算用时和因果回放][p5-report] |

BEST Lab 团队维护 PlumeScanner 基础平台。我的贡献建立在团队的扫描编译器、估计器、采集接口和模拟器之上。Xilin Yan 的相关工作研究固定读数历史下的源强估计。 [Xilin Yan 的 Analysis PR #16][xilin-source]

[audit-commit]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/commit/bba1653e6d6a328697468a835fa98ec81bb6e693
[audit-report]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/bba1653e6d6a328697468a835fa98ec81bb6e693/PlumeScanner/docs/reviews/code-review-2026-10-29.md
[c2-commit]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/commit/3c93923493cc592eb5023268e78b21323f2fef0b
[c2-report]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/3c93923493cc592eb5023268e78b21323f2fef0b/PlumeScanner/docs/scan-order-study.md
[c3-commit]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/commit/2eed618c983e1836f79e960cd27befadd6777f8d
[c3-report]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/2eed618c983e1836f79e960cd27befadd6777f8d/PlumeScanner/docs/c3-active-sensing/README.md
[refresh-commit]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/commit/acd8d60161d4e53cc7a358b80daac151e9e93770
[refresh-report]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/acd8d60161d4e53cc7a358b80daac151e9e93770/PlumeScanner/docs/source-activity-refresh.md
[development-commit]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/commit/a5198d0005311136ba93b81dea1961d05a8b9181
[development-report]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/a5198d0005311136ba93b81dea1961d05a8b9181/PlumeScanner/docs/studies/adaptive-vs-fixed/DECLARATION.md
[development-data]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/a5198d0005311136ba93b81dea1961d05a8b9181/PlumeScanner/outputs/adaptive-vs-fixed/development/summary.csv
[drift-commit]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/commit/2d1e5df5909367cc058b164677f37290708a335d
[heldout-commit]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/commit/9c1ce8cfc361896df458514151653d94ecb4393f
[heldout-report]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/9c1ce8cfc361896df458514151653d94ecb4393f/PlumeScanner/docs/studies/adaptive-vs-fixed/HELDOUT_RESULTS.md
[p5-commit]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/commit/be30a5b03d212b9831cbf581c735242444b360a7
[p5-report]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/be30a5b03d212b9831cbf581c735242444b360a7/PlumeScanner/docs/studies/adaptive-vs-fixed/P5-dev-log.md
[drift]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/blob/2d1e5df5909367cc058b164677f37290708a335d/PlumeScanner/docs/studies/adaptive-vs-fixed/exploratory/REPORT.md
[xilin-source]: https://github.com/BerkeleyExpertSystemTechnologiesLab/Squishy-Methane-Analysis/pull/16
[best-lab]: https://best.berkeley.edu/best-director-alice-m-agogino/
[urap-project]: https://urapprojects.berkeley.edu/detail.php?id=19091-1
