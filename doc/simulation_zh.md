# 正向模拟

[English](simulation.md) · [目录](README_zh.md) · [项目首页](../README_zh.md)

正向模拟从指定的非空根分布区出发，沿给定树生成状态。即使状态空间包含空分布区，根节点、分化后的子代和枝末端抽样也会排除空分布区。可用它探索模型预测或生成模拟观测。结果包含节点状态和每次分化的左右子代状态。需要在给定末端观测的条件下获取沿枝事件时，参见[随机映射](stochastic_mapping_zh.md)。

~~~julia
using Random

root_state = state_index(states, [1])
history = simulate_biogeog_history(tree, states, Model(:DEC), root_state; rng = Random.Xoshiro(42))
tip_states = history.node_states[1:ntips(tree)]
display(collect(zip(tree.tip_labels, [state_text(states, i) for i in tip_states])))
~~~

这里的 `[1]` 指 `states.areanames` 中的第一个区域。`state_index` 返回该分布区在 `states_list_text(states)` 中的位置，对应状态矩阵的一列。记录模拟所用的树、模型参数、根状态、区域顺序和种子。
