## Directory structure


```
project/
├── CLAUDE.md                 # 项目规则
├── INDEX.md                  # 入口：task 列表与当前采用结果
├── data/
│   ├── raw/                  # 原始数据，只读
│   └── reference/            # 外部资源：注释、marker 列表等
├── src/                      # 跨 task 复用的函数
└── tasks/
    ├── 2026-10-20_qc/
    ├── 2026-10-24_integration-harmony/
    ├── 2026-10-27_integration-scvi/
    ├── 2026-10-30_de-pseudobulk/
    │   ├── README.md         # 分析方案、执行记录、结论
    │   ├── scripts/          # 本 task 的执行脚本
    │   ├── outputs/          # 供下游使用的正式产物
    │   ├── figures/
    │   ├── logs/
    │   ├── scratch/          # 探索性内容，不进入 git
    │   ├── microglia/        # 子任务产出
    │   └── astrocyte/
    └── 2026-11-02_de-integration-sensitivity/
```