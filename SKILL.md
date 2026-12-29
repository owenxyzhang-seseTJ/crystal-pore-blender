---
name: crystal-pore-blender
description: 从有序 CIF 计算周期孔隙表面并生成可编辑 Blender 场景。用于 MOF、COF、沸石和分子晶体的孔道可视化、整晶胞或单孔显示、去客体计算但保留客体显示、纵向或横向剖面、透明底和白底科学图，也可批量导出网格。
---

从用户要解释的孔道和交付格式选择计算、显示、渲染或批处理。复用已有结果，只重做受新输入影响的步骤。源结构和数值模型一致时可复用 `compute`，改配色或相机直接 `render`。保留源 CIF、实际参数、原始网格和解析警告。

- 常规整晶胞可用 `crystal-pore-blender run --cif input.cif --out output`，仅导出网格加 `--no-render`。按需用 `doctor` 定位依赖，源码安装用 `python -m pip install .`，渲染需 Blender 4.2+ 或匹配的 bpy。
- 定制用 `init --cif input.cif --out job.json` 获取本次索引，按[参数](references/parameters.md)配置并用 `validate --job job.json` 核对。确认相态和有序模型。默认保留客体，按指定完整分子设 `guest_groups` 计算移除、`guest_images` 原位显示。沿周期键图展开，镜像只用整数晶格平移。
- 按[方法](references/methods.md)选择表面、探针、半径和连通条件，变化后重算场。默认 Contact Surface、1.2 Å 探针和 pymatgen 表格半径。记录半径来源、网格收敛和孔网维度。`all` 包括孤立空腔，外部可达性依据贯通证据判断。Zeo++ 结果引用实际运行记录。
- 用 `cell` 展示孔网。单孔选 `single`，核对锚点、联合客体镜像、有限分量和完整侧壁。无限网络用 `network` 裁剪，有限分子用 `molecules` 补全。侧视、端视和剖切指定 `pore_axis_uvw` 或 `--axis`，唯一一维孔族可自动推断。纵剖用 `run --job job.json --out output/section --mode cutaway --view side`，横剖加 `--section transverse`。
- `render --display output/display --out output/recolored --style style.json` 调整显示半径、平滑、颜色和透明度，保持计算几何。按请求交付 PNG、可编辑 `.blend` 或 OBJ。核对重开的场景、坐标与网格误差，查看成图的可见图层、跨胞键、孔壁、客体和透明边缘。白底图由同一透明图合成。
