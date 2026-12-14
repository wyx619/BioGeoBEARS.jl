# 可运行示例

[English](README.md) · [文档目录](../README_zh.md)

在仓库环境执行 `Pkg.instantiate()` 后，从仓库根目录运行这些命令。每个脚本都使用内存中的合成输入，可独立运行并直接在终端显示结果。

~~~text
julia --project=. doc/examples/01_model_fitting.jl
julia --project=. doc/examples/02_stratified_mapping.jl
julia --project=. doc/examples/03_multiple_trees.jl
julia --project=. doc/examples/04_forward_simulation.jl
~~~

| 脚本 | 内容 |
| --- | --- |
| [01_model_fitting.jl](01_model_fitting.jl) | 比较六种模型并查看根分布区概率 |
| [02_stratified_mapping.jl](02_stratified_mapping.jl) | 时间分层、随机映射与分时段事件计数 |
| [03_multiple_trees.jl](03_multiple_trees.jl) | 汇总多棵分层树上的祖先分布区 |
| [04_forward_simulation.jl](04_forward_simulation.jl) | 从指定的根分布区模拟末端分布 |
