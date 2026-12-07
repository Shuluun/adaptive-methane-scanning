# Scheduling measurements in two public methane archives

[Portfolio home](../README.md) · [中文主页](../README.zh-CN.md)

I used two STFC open-path methane archives to compare measurement schedules on a common clock and budget within each site. Both replays reconstruct path-average concentration from previously delivered measurements. Chilbolton scores time-averaged squared reconstruction error over a controlled release. MIRICO scores squared concentration error across available paths and times. Policy effects are paired within their own site and baseline.

![Selected policy effects and 95% paired intervals in the Chilbolton and MIRICO archive replays.](figures/archive-policy-effects.png)

## Chilbolton · A recent-reading rule improved one of the tested scan periods

The signal autocorrelation reached 1/e within a median resolution interval of **6.65–10.12 s** over 69 release–path cases from 10 controlled releases. This range describes the observed lag resolution. A separate OU policy analysis fitted path-level timescales using training releases only and obtained a median of 5.22 s. The archive provider observed methane concentrations along fixed optical paths. [Damien Weidmann, STFC dataset, 2020, DOI 10.5286/edata/738][chilbolton]

At each nominal sweep period, policies used the same seven paths, visit count, scoring coverage and initial round robin. The adaptive policies shared an oldest-path service rule. A visit delivered the last archived record strictly before its delivery time, and the reconstruction held that reading until the next visit. I summarized the candidate-to-fixed MSE ratio for each release and averaged the ratios across releases. The reported 95% intervals resample whole paired releases.

| Nominal sweep | Recent-reading priority (P-last) | OU-greedy scheduling |
| ---: | ---: | ---: |
| 50 s | **−6.34%** [−10.79, −1.96] | +1.26% [−6.99, +9.81] |
| 60 s | −3.21% [−10.66, +5.81] | +3.16% [−8.96, +17.61] |
| 480 s | −15.77% [−35.77, +3.08] | −7.02% [−30.31, +15.38] |

Percentages are changes in time-averaged reconstruction MSE relative to fixed round robin. Negative values favor the candidate. P-last at 50 s was the only primary comparison to meet the prespecified improvement threshold. Its upper interval bound was below −1%. The wind- and age-priority comparisons remained unresolved at the primary sweep periods.

In a separate leave-one-release-out prediction test, a wind-direction lookup identified the highest-enhancement path 12.54% of the time at a 10 s lead, compared with 46.24% for carrying the previous ranking forward. The median change in short-block averaged wind direction over 60 s was 14.56°. These checks use timestamped archive observations and address different questions from sweep-policy error. [Chilbolton source and associated study][chilbolton]

## MIRICO · Static weighting beat the OU index in the fastest replay

The archival within-path median revisit was **121.6 s**. I enforced a budget of three selected paths at each eligible frame, used last-observation carry-forward for the other paths, and scored the mean of frame-level MSE in ppm². The previously inspected validation segment contained 13,868 scored frames at the native cadence. All comparisons on that segment are exploratory. I estimated policy parameters using the development segment and used paired UTC-day block bootstrap intervals. [Damien Weidmann, STFC dataset, 2023, DOI 10.5286/edata/919][mirico]

At 121.6 s, variability-weighted fixed allocation (WFIX) reduced MSE **37.49%** relative to round robin [31.04%, 44.35%]. WFIX weights paths by the standard deviation of successive concentration differences in development data. The variance-and-age rule reduced MSE 33.60%, and the mixed recent-enhancement and weighted-age rule reduced MSE 39.81%, each relative to round robin.

I modeled path-average concentration as an Ornstein–Uhlenbeck (OU) process. Under a stationary OU approximation, the expected squared error of carrying a reading of age *a* is `2 × variance × [1 − exp(−a/τ)]`. OU-greedy prioritizes the largest current costs. Whittle scheduling uses an index that accounts for future costs of waiting. The 11 paths had development-segment 1/e timescales of 2.32–3.80 h, with a median of **3.53 h**. These describe path-average concentration persistence on the archive grid. They represent a different measurement scale and analysis window from the seconds-scale Chilbolton controlled releases.

At 121.6 s the OU calculation predicted an **11.17% MSE reduction** for Whittle scheduling relative to WFIX. The archive replay gave **14.22% higher MSE**. Removing reflector ID 4 still left **12.01% higher MSE** [6.58%, 17.70%] than WFIX at that cadence.

| Decision interval | Whittle versus WFIX | Whittle versus OU-greedy |
| ---: | ---: | ---: |
| 121.6 s | **+14.22%** [+9.02, +20.60] | +4.01% [−3.09, +12.20] |
| 243.2 s | +5.53% [−2.48, +15.21] | +3.88% [−2.22, +11.68] |
| 486.4 s | +11.51% [+2.47, +18.18] | +11.26% [+2.79, +18.42] |
| 972.8 s | −0.83% [−7.80, +9.11] | +5.15% [−4.26, +16.13] |

Percentages are exploratory changes in frame-based MSE relative to the named baseline. Positive values indicate higher error. Under the model, the cost approaches twice the variance as a reading grows old relative to τ. With no minimum coverage requirement, waiting costs in that regime can favor revisiting high-variance paths and starving other paths. The archive result supports keeping fixed, variance-weighted allocation as a reference and testing intended coverage explicitly.

## A common revisit constraint reduced late WFIX and OU-greedy visits

I added the same eight-decision-step coverage rule to each policy. At 121.6 s per decision, the target revisit interval is 972.8 s. The development-only check scored 33,204 frames. The rule preserved the seven deployable policies’ MSE ranking at this cadence, and Whittle still had higher MSE than WFIX and OU-greedy.

| Comparison at 121.6 s | Without constraint | With eight-step constraint |
| --- | ---: | ---: |
| Whittle versus WFIX | +15.03% [+7.32, +24.52] | +12.67% [+5.48, +23.07] |
| Whittle versus OU-greedy | +28.17% [+13.68, +45.03] | +25.36% [+11.58, +43.48] |

Late completed revisits fell from 1,094 to 755 for WFIX and from 2,913 to 763 for OU-greedy, out of 99,612 completed revisits per policy. Missing frames, unavailable paths and a fixed visit budget can prevent a scheduled revisit. An independent replay reproduced the selected round-robin, WFIX and OU-greedy validation scores.

## Sealed MIRICO segment · The planned comparison was unresolved

I froze the setting, comparisons, decision rule, parameter table and code with SHA-256 hashes, then ran the protocol once on 2021-08-21 to 2021-09-12 UTC. The main setting used all 11 paths, three visits per 121.6 s frame and the eight-step revisit rule. It scored 12,202 frames over 21 UTC days. Earlier exploratory work had touched August–September data on dates I could not fully audit, so I describe this as the first run under the frozen protocol, not as a strictly blind test.

| Planned comparison (main setting) | Change in MSE [paired 95% interval] | Decision |
| --- | ---: | --- |
| Whittle versus WFIX | **−5.27%** [−17.07, +14.03] | Unresolved |
| Whittle versus OU-greedy | +0.94% [−6.57, +15.35] | Unresolved |

Negative values favor Whittle. The development segment had pointed the other way (Whittle +12.67% versus WFIX). Across all 16 sensitivity settings (four scan intervals, with and without reflector ID 4, with and without the revisit rule), Whittle's point estimate was lower than WFIX's, and four of the 16 intervals excluded zero. An independent implementation matched the main-setting scores to within 2 × 10⁻¹⁶ ppm². [Planned results](../evidence/mirico-sealed-primary.csv) · [All settings](../evidence/mirico-sealed-contrasts.csv) · [Policy scores](../evidence/mirico-sealed-policy-m1.csv)

**Exploratory follow-up.** After seeing the planned result, I reran the frozen code unchanged and extracted paired intervals for the recent-enhancement rules. The mixed weighted-age and recent-enhancement rule (MIXW) had **26.7% lower MSE** than WFIX at the main setting [8.7%, 41.9%]. Its lower bound was above zero in all 16 settings, with point estimates of 19.7–40.0%. WFIX did not show a resolved gain over round robin in any setting. On this segment, WFIX's 37.49% validation-segment gain over round robin fell to 5–10%. Recent-enhancement rules kept roughly their earlier gain. This comparison was added after the planned analysis, and the 16 settings share one data segment. [Exploratory intervals](../evidence/mirico-sealed-signal-vs-age-exploratory.csv)

## Public infrared video diagnostic

I replayed three fixed-path passes on one recording from the public VOC-IRLeak dataset and checked the samples with an independent decoder. All **72/72** grayscale readings matched. The median absolute grayscale change across each of the two revisits was one unit. This result checks observation extraction and ordering on a VOC infrared recording. [Shen et al., VOC-IRLeak dataset][voc] · [Associated paper][voc-paper]

## 中文摘要

Chilbolton 公共档案的有限分辨率下，光路平均甲烷信号的典型去相关时间为 **6.65–10.12 秒**。在 50 秒等访问预算回放中，近期读数优先相对固定轮巡降低重建均方误差 **6.34%**。MIRICO 在 121.6 秒、每帧三条光路的探索性回放中，按读数变化幅度分配的固定调度相对轮巡降低误差 **37.49%**。OU 模型预测 Whittle 调度可进一步降低误差。档案回放中，Whittle 相对固定加权调度的误差高 **14.22%**，删除一条光路后仍高 **12.01%**。开发段的共同复访约束减少了部分长间隔。按冻结协议在 8 月 21 日至 9 月 12 日封存段只运行一次，预设的 Whittle 对固定加权比较未分辨（误差 −5.27%，区间 −17.07% 至 +14.03%）。事后追加的探索性比较中，近期增强规则在 16 个设置里都比固定加权误差低，主设置低 26.7%。公开 VOC 红外录像的 **72/72** 个定点灰度读数也通过了独立解码核对。

[chilbolton]: https://edata.stfc.ac.uk/items/5c88d121-0e19-4840-a26b-499dba49419a
[mirico]: https://edata.stfc.ac.uk/items/5559b834-6044-43f5-bb96-f458f3153a95/full
[voc]: https://doi.org/10.5281/zenodo.18780694
[voc-paper]: https://doi.org/10.1016/j.measurement.2025.119085
