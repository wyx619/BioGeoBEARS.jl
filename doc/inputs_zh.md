# 树与地理数据

[English](inputs.md) · [目录](README_zh.md) · [项目首页](../README_zh.md)

使用有根、二叉且带枝长的 Newick 树。树的末端名称必须和分布文件中的名称完全匹配。枝长单位决定扩散和局部灭绝的单位。涉及年龄的分析（包括时间分层和化石）应使用超度量树：`node_times_bp` 按 `tree_height(tree) .- node_depths(tree)` 计算，非超度量树的末端可能得到正年龄。用 `tree.tip_labels` 核对末端顺序，用 `prt_table(tree)` 或 `node_times_bp(tree)` 查看节点编号和年龄。

Lagrange PHYLIP 首行给出分类单元数、区域数和可选的区域名称。其余各行按首行顺序为每个区域提供一个编码。

~~~text
4 3 (A B C)
a 100
b 110
c 010
d 001
~~~

- `1` 表示存在，`0` 表示缺失。
- 设置 `use_ambiguities = true` 后，`?` 表示是否存在未知。默认设置会把它视为缺失。读取器默认拒绝整行都是问号的数据。
- 全零行表示空分布区，要求状态空间包含该状态。

`read_lagrange_phylip` 返回 `TipRanges`。直接传给 `fit_model` 时，函数按分类单元名称匹配，并支持 `use_ambiguities`。如果直接传入似然矩阵，行必须按 `tree.tip_labels` 排列，列必须按 `states_list_text(states)` 排列。

`max_range_size` 至少应等于最大观测分布区的区域数。自行调用 `tip_condlikes` 时，传入状态空间的 `max_range_size` 和 `include_null_range`。所有地理输入都应使用相同的区域顺序。事件标签会拼接区域代码，而 `simulate_source_areas!` 会逐字符解析这些标签；需要抽样或汇总扩散源区时，区域名必须使用单字符。
