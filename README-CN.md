# Mini Communication Complexity（迷你通信复杂度）

**从零开始、零依赖的 C 语言实现**，涵盖通信复杂度理论——从 Yao 的双人模型和下界技术（秩方法、差异法、欺骗集法），到信息复杂度、直和定理、提升定理、多方 NIH 模型以及量子通信复杂度。每个模块对应 MIT/CMU 研究生水平课程，将 Kushilevitz & Nisan 以及 Rao & Yehudayoff 的经典教科书结论转化为可运行的 C 代码。

## 子模块总览

| 子模块 | 主题 | 参考课程 |
|-----------|--------|-------------|
| [mini-yao-two-party-model](mini-yao-two-party-model/) | 确定性/随机化/非确定性协议，经典通信问题（DISJ、EQ、IP），下界方法，协议树 | MIT 6.895, CMU 15-859, Kushilevitz & Nisan 第1-3章 |
| [mini-rectangle-rank-method](mini-rectangle-rank-method/) | 组合矩形，秩下界，欺骗集方法，对数秩猜想，符号秩，矩阵分解范数 | MIT 6.895, CMU 15-859, Rao & Yehudayoff 第1-2章 |
| [mini-discrepancy-method](mini-discrepancy-method/) | 差异法，符号矩阵，谱界，Yao 极小极大原理，乘法权重更新，分布复杂度 | MIT 6.895, IAS/Princeton CS 522, K&N 第3-4章 |
| [mini-information-complexity](mini-information-complexity/) | 信息代价，协议压缩，信息论直和定理，联合分布，交互式信息测度 | MIT 6.895, Barak-Braverman-Chen-Rao, Braverman 2014 |
| [mini-direct-sum-theorem](mini-direct-sum-theorem/) | 直积定理，直和节省，摊销通信，流式空间下界，信息复杂度归约 | MIT 6.895, Jain-Radhakrishnan-Sen, Braverman-Rao |
| [mini-lifting-theorems](mini-lifting-theorems/) | 决策树提升，复合函数，小工具函数（Index、IP），查询到通信的模拟，查询复杂度测度 | MIT 6.895, Göös-Pitassi-Watson, Raz-McKenzie |
| [mini-multiparty-nih-model](mini-multiparty-nih-model/) | k 方 Number-In-Hand 模型，SM/协调者协议，柱面交集，频率矩，GIP，分布式数据库连接 | MIT 6.895, CMU 15-859, Chakrabarti 等 |
| [mini-quantum-communication-comp](mini-quantum-communication-comp/) | 量子协议，指数级指纹节省，量子下界方法，量子比特通信 vs. 经典比特 | MIT 6.845, Nielsen & Chuang, de Wolf |

## 设计理念

- **零外部依赖** — 纯 C（C99/C11），仅使用 `libc` 和 `libm`
- **模块自包含** — 每个目录自带 `Makefile`、`include/`、`src/`、`examples/`、`tests/`
- **理论到代码的映射** — 每个模块将教科书定理、下界证明和协议构造直接实现为可调用的 C 函数
- **教学清晰性** — 代码对应按讲座编号的概念（L1-L8），附有详尽的原始论文引用注释

## 构建方式

每个模块相互独立。进入模块目录后运行：

```bash
cd mini-yao-two-party-model
make all    # 构建全部
make test   # 运行测试
```

需要 **GCC** 和 **GNU Make**。

## 项目结构

```
mini-communication-complexity/
├── mini-yao-two-party-model/          # Yao 双人模型、经典通信问题、下界方法
├── mini-rectangle-rank-method/        # 矩形秩下界、欺骗集、对数秩猜想
├── mini-discrepancy-method/           # 差异法、Yao 极小极大原理、MWU 算法
├── mini-information-complexity/       # 信息论通信复杂度
├── mini-direct-sum-theorem/           # 直和/直积定理、摊销通信
├── mini-lifting-theorems/             # 从决策树提升到通信协议
├── mini-multiparty-nih-model/         # k 方 Number-In-Hand 模型、SM/协调者协议
└── mini-quantum-communication-comp/   # 量子通信复杂度、指纹协议
```

## 许可证

MIT
