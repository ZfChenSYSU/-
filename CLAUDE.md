# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## 项目概述

通信原理实验（2025春），围绕 WiFi 802.11a 的完整物理层信号调制流程。包含理论文档和 MATLAB 仿真代码。

## MATLAB 执行方式

MATLAB 安装在 `D:/MATLAB/bin/matlab.exe`。运行脚本：

```bash
"D:/MATLAB/bin/matlab.exe" -nodesktop -nosplash -r "run('wifi80211_complete_flow.m'); quit"
```

所有 `.m` 文件也可以分段复制到 VS Code 的 Jupyter kernel 中交互式执行（通过 `mcp__ide__executeCode`）。

## 文件说明

- **`wifi80211_complete_flow.m`** — 主仿真脚本。完整覆盖 802.11a 信号链：比特生成 → 扰码 → 卷积编码 → 交织 → 星座映射 → 导频插入 → 子载波映射 → IFFT → CP → 加窗 → 脉冲成形对比（升余弦 vs 矩形） → IQ 调制 → DAC 建模。脚本会自动弹出多个图形窗口展示各阶段结果。顶部参数（调制方式、符号数、滚降系数等）可直接修改。
- **`OFDM调制过程.md`** — 理论文档：OFDM 中如何通过 DAC + 脉冲成形将离散序列 \(x_n\) 变为连续波形 \(x(t)\)。核心结论：802.11 使用 OFDM 符号加窗而非逐采样升余弦滤波。
- **`FFT点数.md`** — 理论文档：为何 52 个子载波使用 64 点 IFFT（2 的幂约束、DC 置零、保护带设计）。
- **`信号调制全流程.txt`** — 仿真任务需求描述，是 `wifi80211_complete_flow.m` 的设计依据。

## IEEE 802.11a 关键参数（20MHz 模式）

| 参数 | 值 |
|------|-----|
| FFT 点数 | 64 |
| CP 长度 | 16 采样点 |
| 数据子载波 | 48 |
| 导频子载波 | 4 |
| 子载波间隔 | 312.5 kHz |
| 符号时长 | 4.0 us (3.2 + 0.8 CP) |
| 卷积码 | K=7, R=1/2, g=[133 171]₈ |

子载波映射：DC（索引 0）置零，保护带（±27~±32）置零，数据分布在不连续的两段正负频率区间。