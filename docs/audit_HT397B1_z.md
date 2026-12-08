# HT397B1 z 错位定位报告（P0 审查回传 · 之一）

日期：2026-12-08　执行：全部核对在服务器 10.13.8.200 上完成

## 1. 结论（TL;DR）

线上 HT397B1 体积的 **z 物理标度整体错 2 倍**：管线按"每张切片 10 µm"赋 z，
而原始研究（Storrs et al., Cancer Discov 2026, CD-26-0012；作者仓库
estorrs/3d-analysis 的 `section_to_z` 映射）为 **5 µm/张，z = (切片号−1) × 5 µm**。
所有层（H&E 纹理、CODEX 细胞、微血管 mesh、组织/血管 mesh、bbox）
使用的是同一套错误坐标，因此**层间相对配准内部自洽，但绝对物理 z 全部 ×2**。
当前线上显示体积厚 600 µm，实际标本跨度应为 **305 µm**（U1–U61）。

## 2. 切片身份鉴定（原始文件名解析）

配准输入（`output/serial3d_v3/ht397/imgs/`）与 HTAN 生物样本库
（`htan_meta/biospecimen.parquet`，HTA12_253 = HT397B1）：

| 层 | 文件/样本 ID | 切片号 | 模态 |
|---|---|---|---|
| sec_0 | HT397B1-S1H3A1U1Bp1 | **U1** | Visium + H&E |
| sec_1 | HT397B1-S1H3A1U21Bp1 | **U21** | Visium + H&E |
| sec_2 | HT397B1-S1H3A1U41Bp1 | **U41** | Visium + H&E |
| sec_3 | HT397B1-S1H3A1U61Bp1 | **U61** | Visium + H&E |
| CODEX | HT397B1-S1H3A1-U2_20230315 | **U2** | CODEX 25 标 |
| CODEX | HT397B1-S1H3A1-U12_20230316 | **U12** | CODEX |
| CODEX | HT397B1-S1H3A1-U22（**两次扫描** 20230316 / 20230413） | **U22** | CODEX |
| CODEX | HT397B1-S1H3A1-U31_20230407 | **U31** | CODEX |

注意：早先把 "U21Bp1" 误读为 "U2"，实际是 **U21**（U1/U21/U41/U61 等距 20 张，
与 manifest 的 0/200/400/600 µm 猜想相互印证了这个误读的来源）。

## 3. z 值对照表（错位定位）

依据：作者 `section_to_z`（HT704B1，同队列同 protocol，12 个切片号全部严格满足
z=(n−1)×5 µm，无例外）；FFPE Visium/CODEX 标准 5 µm 切片。

| 资产 | 切片号 | 线上 z (µm) | 应为 z (µm) | 误差 |
|---|---|---|---|---|
| H&E sec_0 | U1 | 0 | 0 | 0 |
| H&E sec_1 | U21 | 200 | **100** | **+100** |
| H&E sec_2 | U41 | 400 | **200** | **+200** |
| H&E sec_3 | U61 | 600 | **300** | **+300** |
| CODEX 细胞带 1 | U2 | 10 | **5** | +5 |
| CODEX 细胞带 2 | U12 | 110 | **55** | +55 |
| CODEX 细胞带 3 | U22 | 210 | **105** | +105 |
| CODEX 细胞带 4 | U31 | 310 | **155** | +155 |
| 21 层合成补全层 | — | 10–310 均布 | 5–155 均布 | ×2 |
| bbox.z / 体积厚度 | — | 600 | **305** | ×2 |
| microvessels mesh（CD31-kNN 推断） | — | 同上 4 带 | 同上修正 | ×2 |

错位性质：**全局 z 标度因子错误（×2）**，非逐层随机错位。
所有资产共用同一错误标度 ⇒ 层与层之间没有相对剪切，
但任何"物理厚度/深度/距离"的读数都是真实值的 2 倍。

## 4. 其他已核实的溯源问题（随附）

1. **CODEX→H&E 的 xy 配准是跨切片借帧**：CODEX U2/U12/U22/U31 分别 ECC 配准到
   Visium 切片 U1/U21/U21/U41 的 H&E 帧。U12、U22 的细胞 xy 落在相距
   **45 µm（9 张切片）** 的邻居切片形态上；配准相关系数 cc=0.61–0.87，
   U22 仅 0.61，需按独立地标补 TRE 量化。
2. **U22 有两次扫描**（20230316 与 20230413，HTAN 为不同 file），当前细胞表
   `HT397B1-U22.txt` 未记录取自哪一次，需补版本记录。
3. **manifest 遗留字段**：`cells3d_codex.json` 从旧 DeepSpatial 时代
   `cells3d.json` 继承了 `"source": "deepspatial_recon"`、slices 0/200/400/600、
   bbox z_max 600，全部为错误/过期值。
4. **微血管 mesh** 元数据已自述 `codex_cd31_endothelial_knn`（推断资产），
   层间血管连通为 kNN 外推，**未测**。
5. **细胞渲染符号**：核半径=0.55×胞质半径为任意常数；球形/椭球为显示符号，
   非实测形态；免疫细分型（T/CD8/Treg/DC）在 5 类配色中被合并损失。
6. **H&E 只有 4 张**（Visium 切片），z=5–155 区间内的 CODEX 带之间没有
   实测形态学参照，层间补全层（占 76% 细胞）为合成资产。
7. HT206B1 的 manifest 又写了另一套 z（0/10/20/30 µm），同法待核。

## 5. 修复方案（待确认后执行）

1. 引入 `slice_id → z_um` 显式映射表（版本化，随数据入 git）：
   `z(U_n) = (n−1) × 5 µm`，资产全部引用 slice_id，不再裸写 z。
2. 重出 cells3d_codex（z: 5/55/105/155）、microvessels、tissue/vessels mesh、
   bbox、slices（0/100/200/300）→ 全局除 2；补全层重生成（5–155 µm）。
3. manifest 分级标注 measured / segmented / inferred / synthetic，
   删除 deepspatial_recon 遗留字段，记录 U22 扫描版本。
4. 逐层叠加检查图（CODEX 密度 vs 邻居 H&E 的棋盘格）随报告存档。
5. 向作者仓库确认 HT397B1 的 mushroom config `section_positions`（HT704B1
   已有 5 µm 铁证，HT397B1 同 protocol 但需直接证据）；若作者回复不同，
   按作者值重出。
