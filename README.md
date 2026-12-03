# 讲解石 · Speaking Stone

可 3D 打印的仿岩石套装。小号高度 45 mm，按估算的原型尺寸制作成 1:6 微缩模型。三个尺寸都有 13 个出声孔，可以从底部依次套叠。小号配一个四爪压入式底盖。

![讲解石三个尺寸、底盖和套叠剖面](images/nested-stones.png)

| 部件 | 外形尺寸（宽 × 深 × 高） |
| --- | --- |
| [小号 STL](models/Speaking_Stone_Small.stl) | 43 × 32 × 45 mm |
| [中号 STL](models/Speaking_Stone_Medium.stl) | 64.8 × 49.1 × 68.0 mm |
| [大号 STL](models/Speaking_Stone_Large.stl) | 88.5 × 67.6 × 95.1 mm |
| [小号底盖 STL](models/Bottom_Cap.stl) | 32.8 × 24.7 × 5.4 mm |

## 打印和装配

[整盘 3MF](print/Speaking_Stone_Nested_Set.3mf) 适用于 Bambu Studio，预排小号 10 个、中号 2 个、大号 1 个和底盖 2 个。查看[排盘图](images/plate-layout.png)。

切片验证使用 Bambu A1 的 256 × 256 mm 盘面、0.4 mm 喷嘴、通用 PLA、0.20 mm 层高、2 道墙与 15% 填充。平底贴盘，底盖卡爪向上，逐层打印，关闭支撑。切片预计约 11 小时 32 分钟和 238 g PLA。实际用时取决于打印机、材料和参数。

### 小号 20 个一盘

| 3MF | 盘面 | 小号 | 模型最小间距 | Bambu Studio 切片估时 | PLA 估重 |
| --- | --- | ---: | ---: | ---: | ---: |
| [A1 mini 版](print/Speaking_Stone_Small_20_Up_A1_Mini.3mf) | 180 × 180 mm | 20 | 1.83 mm | 12 小时 47 分钟 | 231 g |
| [A1 版](print/Speaking_Stone_Small_20_Up_A1_256.3mf) | 256 × 256 mm | 20 | 3.20 mm | 12 小时 54 分钟 | 231 g |

两盘使用原尺寸小号模型、0.4 mm 喷嘴及 0.20 mm 层高，逐层打印，关闭支撑和 Brim。Mini 版前沿留出 6 mm。

### 小号密排盘

| 3MF | 小号 | 中号 | 大号 | 底盖 | Bambu Studio 切片估时 | PLA 估重 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [全小号盘](print/Speaking_Stone_Small_36_Up.3mf) | 36 | 0 | 0 | 0 | 22 小时 57 分钟 | 416 g |
| [混装盘](print/Speaking_Stone_Mixed_26_Small.3mf) | 26 | 2 | 1 | 2 | 21 小时 33 分钟 | 423 g |

两盘均使用上述 A1 参数，模型外廓间距至少 3.2 mm。底面贴盘，逐层打印，切片关闭支撑和 Brim。


套叠时让出声孔朝向同一侧，从底部把小号装入中号，再将中号装入大号。两级套入的模型最小表面间隙均约 0.92 mm。小号套入中号前取下底盖。单独使用小号时，四爪向内轻压底盖，挡边与石体底面贴合。卡爪紧度以首件试配为准。

## 内置播放模块

中号腔体可分开放置 34 × 26 × 10 mm 的播放器（含插头）、18 × 18 × 20 mm 的电池盒和 Ø27 × 6 mm 的薄喇叭。可试装 CH7002M 4 MB 按键播放板与 8 Ω 喇叭。三颗 AG13 串联时应先用目标音量实测完整播放。音频可从电脑经 USB 拷入模块。播放组件仍处于选型阶段。

## 重新生成模型

需要 Python 3.9 或更高版本，以及支持 C++17 的编译器。下面的命令可以在 Visual Studio 的开发者 PowerShell 中从仓库根目录运行。

```powershell
New-Item -ItemType Directory -Path build -Force | Out-Null
python src/build_nested.py build/build_nested.cpp
Push-Location build
cl /nologo /O2 /EHsc /std:c++17 ../src/build_stone.cpp /Fe:build_stone.exe
cl /nologo /O2 /EHsc /std:c++17 build_nested.cpp /Fe:build_nested.exe
cl /nologo /O2 /EHsc /std:c++17 ../src/decimate_stone.cpp /Fe:decimate_stone.exe
.\build_stone.exe small_raw.stl 0.32
.\decimate_stone.exe small_raw.stl Speaking_Stone_Small.stl 225000
.\build_nested.exe Speaking_Stone_Small.stl medium_raw.stl 1.50 0.32 medium_cavity.json
.\decimate_stone.exe medium_raw.stl Speaking_Stone_Medium.stl 260000
.\build_nested.exe Speaking_Stone_Medium.stl large_raw.stl 2.05 0.42 large_cavity.json
.\decimate_stone.exe large_raw.stl Speaking_Stone_Large.stl 340000
python ../src/build_bottom_cap.py Speaking_Stone_Small.stl Bottom_Cap.stl
Pop-Location
```

`tools/check_stone_stl.py` 检查 STL 的尺寸、连通性、封闭性和底平面。`tools/check_mesh_nesting.cpp` 检查套叠位置下两个模型的干涉和最小表面距离，运行时依次传入外层与内层 STL。

## 发布草案

建议将生成器和检查工具按 [MIT](https://choosealicense.com/licenses/mit/) 授权，将项目的设计网格和预览图按 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/deed.zh-hans) 授权。待发布人确认授权和署名后添加正式许可证。Bambu Studio 打印预设随项目文件保留。
