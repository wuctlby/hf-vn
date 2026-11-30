# dev-v0pT · charmbulk（src_charmbulk）

D0（charm-bulk）分析中稀疏直方图（THnSparse）的轴模型与预处理术语。

## Language

**derived_axes**:
按 sparse 名字定义的"预处理保留轴"有序变量名列表，描述 `hSparse{name}` 保留哪些轴及其顺序。
_Avoid_: RETAINED_AXES、kept axes

**原始布局**（original layout）:
上游 ROOT 稀疏（如 `hBdtScoreVsMassVsPtVsPtBVsYVsOriginVsD0Type`）的完整轴顺序与索引。存在两套：flook2023（11 轴）与 flook_25（13 轴），ScorePrompt/FD 与 Cent/NPvContr 互换。

**派生布局**（derived layout / preprocessed layout）:
`hSparse{name}` 的实际轴顺序，是**原始布局**按 `derived_axes[name]` 子集化并重编号后的结果。

**kept_axes**:
预处理时传入 `THnSparse::Projection` 的原始轴索引列表，等于 `[原始axes[var] for var in derived_axes[name]]`。

**title 驱动解析**（title-driven axis resolution）:
由稀疏各轴的 `GetTitle()` 按有序子串规则（`AXIS_TITLE_RULES`）动态构建 `{变量名: 轴索引}`，而非硬编码索引，从而兼容多套上游布局。
