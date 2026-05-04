# qPCR 2^-ΔΔCT 相对表达量分析器

[![Python](https://img.shields.io/badge/Python-3.9%2B-blue)](https://www.python.org/)
[![PyQt6](https://img.shields.io/badge/PyQt6-6.0%2B-green)](https://www.riverbankcomputing.com/software/pyqt/)
[![License](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

> **Make qPCR Great Again**

一个基于 **2^-ΔΔCT 方法** 的 qPCR 相对表达量分析桌面软件，支持数据录入、自动计算、统计分析和图表导出，适合生物实验室日常使用。

---

## ✨ 功能特性

### 数据管理
- 📊 **表格输入**：行为基因-重复，列为分组，符合实验记录习惯
- 📋 **Excel 直接粘贴**：从 Excel 复制数据，在表格中按 `Ctrl+V` 直接粘贴
- 🧬 **基因管理**：添加/删除/编辑基因名称和重复数（支持 1-10 次重复）
- 📁 **分组管理**：添加/删除/编辑分组名称
- 🎯 **内参基因选择**：下拉框选择内参基因（如 Actin、GAPDH）
- 🔄 **对照组切换**：下拉框选择对照组，计算结果实时更新

### 计算与统计
- 🧮 **自动计算**：ΔCT → ΔΔCT → 2^-ΔΔCT，实时更新
- 📈 **统计分析**：单因素方差分析（One-way ANOVA）
- 🔤 **显著性标记**：Tukey HSD 多重比较，柱子上方标注小写字母
  - 共享字母 = 差异不显著（p ≥ 0.05）
  - 无共享字母 = 差异显著（p < 0.05）
- 📋 **结果表格**：显示每个基因在各分组的均值和标准差

### 图表与导出
- 🎨 **颜色调整**：点击任意柱子，弹出颜色选择器修改该分组颜色
- 📝 **图表定制**：
  - 图片标题、X/Y 轴标题自定义
  - 图片尺寸（英寸）
  - X 轴标签旋转角度（0°-90°）
  - 显示/隐藏柱上数值
  - 黑色/无边框切换
- 💾 **导出格式**：PNG（位图）、PDF（矢量）、SVG（矢量）
- 📐 **DPI 设置**：72-600 dpi 可调，满足印刷需求

### 界面设计
- 🪟 **扁平化 UI**：现代简约风格，无圆角
- ↔️ **可拖拽面板**：左右、上下分割均可自由调整
- 🖥️ **跨平台**：支持 Windows、Linux、macOS

---

## 📸 界面预览

```
┌─────────────────────────────────────────────────────────────┐
│  文件  帮助                                                  │
├──────────────────────┬──────────────────────────────────────┤
│  基因操作            │  图片编辑选项                         │
│  [+添加] [-删除] [✎] │  图片标题: [______________]          │
│  内参基因: [Actin ▼] │  X轴标题:  [______________]          │
│                      │  Y轴标题:  [Relative Expression...]  │
│  分组操作            │  图片宽度: [8] 英寸                   │
│  [+添加] [-删除] [✎] │  图片高度: [6] 英寸                   │
│  对照组: [对照组 ▼]  │  X轴角度:  [45] °                    │
│                      │  显示数值: [是 ▼]  黑色边框: [是 ▼]  │
├──────────────────────┤  输出DPI:  [300] dpi                  │
│  数据输入            │  保存格式: [PNG ▼]                    │
│  ┌────────┬──────┐  │                                      │
│  │基因-重复│对照组│处理1│处理2│  │  [调整颜色] [保存图片]              │
│  ├────────┼──────┤  │                                      │
│  │Actin-1 │ 28.3 │ 28.5│ 28.1│  │  ┌──────────────────────────────┐  │
│  │Actin-2 │ 28.1 │ 28.4│ 28.2│  │  │                              │  │
│  │Actin-3 │ 28.2 │ 28.6│ 28.0│  │  │      [柱状图 + 误差线]        │  │
│  │GeneA-1 │ 25.1 │ 22.3│ 21.5│  │  │      a    ab     b           │  │
│  │GeneA-2 │ 25.0 │ 22.1│ 21.6│  │  │      ▓▓▓  ▓▓▓▓  ▓▓▓▓▓       │  │
│  │GeneA-3 │ 25.2 │ 22.4│ 21.4│  │  │      ▓▓▓  ▓▓▓▓  ▓▓▓▓▓       │  │
│  └────────┴──────┘  │  │                              │  │
│                      │  └──────────────────────────────┘  │
├──────────────────────┴──────────────────────────────────────┤
│  计算结果                                                   │
│  ┌──────────┬─────────┬─────────┬─────────┐                │
│  │          │  对照组  │  处理1   │  处理2   │                │
│  │ GeneA(均值)│ 1.0000  │ 6.9644  │ 12.1257 │                │
│  │ GeneA(标准差)│ 0.0000  │ 0.3826  │ 0.3826 │                │
│  └──────────┴─────────┴─────────┴─────────┘                │
└─────────────────────────────────────────────────────────────┘
```

---

## 🚀 快速开始

### 方式一：直接运行源码（推荐开发/调试）

**系统要求**：Python 3.9+

```bash
# 1. 克隆仓库
git clone https://github.com/yourusername/qpcr_analyzer.git
cd qpcr_analyzer

# 2. 安装依赖
pip install -r requirements.txt

# 3. 运行
python qpcr_analyzer.py
```

### 方式二：Windows 可执行文件（推荐终端用户）

下载 releases 中的 `qPCR_Analyzer.exe`，双击即可运行，无需安装 Python。

---

## 🛠️ 构建指南

### Windows 打包为单文件 EXE

#### 方法 1：自动构建（推荐）

```cmd
cd C:\Users\xiaoy\qpcr_analyzer
build.bat
```

构建完成后，可执行文件位于 `dist\qPCR_Analyzer.exe`。

#### 方法 2：手动构建

```cmd
# 安装依赖
pip install -r requirements.txt
pip install pyinstaller

# 执行打包（约需 5-15 分钟）
pyinstaller --onefile --windowed --name qPCR_Analyzer qpcr_analyzer.py
```

#### 常见问题

| 问题 | 解决方案 |
|------|----------|
| DLL load failed (scipy) | 添加 `--collect-all scipy` 参数 |
| 文件太大（200-400MB） | 正常现象，单文件包含所有依赖 |
| 杀毒软件误报 | PyInstaller 通病，添加信任即可 |
| 构建失败 | 清理缓存：`rmdir /s /q build dist` |

更多细节请参阅 [BUILD_GUIDE.md](BUILD_GUIDE.md)。

---

## 📖 使用教程

### 1. 准备实验数据

在表格中输入 CT 值：

| 基因-重复 | 对照组 | 处理组1 | 处理组2 |
|-----------|--------|---------|---------|
| Actin-1   | 28.3   | 28.5    | 28.1    |
| Actin-2   | 28.1   | 28.4    | 28.2    |
| Actin-3   | 28.2   | 28.6    | 28.0    |
| GeneA-1   | 25.1   | 22.3    | 21.5    |
| GeneA-2   | 25.0   | 22.1    | 21.6    |
| GeneA-3   | 25.2   | 22.4    | 21.4    |

**说明**：
- 每行是一个基因的某次技术重复
- 每列是一个生物学分组
- 至少需要 2 个基因（1 个内参 + 1 个目的基因）
- 每个分组每个基因至少 3 次重复（推荐）

### 2. 设置分析参数

1. **选择内参基因**：从下拉框选择（如 Actin）
2. **选择对照组**：从下拉框选择对照分组
3. 软件自动计算并显示结果

### 3. 调整图表

- **修改颜色**：点击任意柱子 → 选择颜色 → 该分组在所有子图中同步变色
- **自定义标题**：在右侧面板输入图片标题、轴标题
- **调整尺寸**：设置宽度和高度（英寸）
- **旋转标签**：调整 X 轴角度避免重叠

### 4. 导出结果

- **保存图片**：点击"保存图片"按钮，选择格式（PNG/PDF/SVG）
- **导出数据**：菜单栏 → 文件 → 导出数据与结果(CSV)
- **右键菜单**：在图表区域右键，快速导出或刷新

---

## 🔬 计算原理

### 1. ΔCT 计算

对于每个重复：
```
ΔCT = CT(目的基因) - CT(内参基因)
```

### 2. ΔΔCT 计算

```
ΔΔCT = ΔCT(处理组) - mean(ΔCT(对照组))
```

### 3. 相对表达量

```
相对表达量 = 2^(-ΔΔCT)
```

### 4. 统计检验

- **ANOVA**：检验各组间差异是否显著
- **Tukey HSD**：两两比较，生成字母标记
  - 共享字母：p ≥ 0.05（不显著）
  - 无共享字母：p < 0.05（显著）

---

## 📁 项目结构

```
qpcr_analyzer/
├── qpcr_analyzer.py          # 主程序（单文件，~1800 行）
├── requirements.txt          # Python 依赖
├── build.bat                 # Windows 自动构建脚本
├── qPCR_Analyzer.spec        # PyInstaller 配置文件
├── BUILD_GUIDE.md            # 详细构建指南
├── MANUAL_BUILD.txt          # 手动构建备忘
├── README.md                 # 本文件
├── qpcr-icon.ico             # 程序图标
├── qpcr-icon-128px.svg       # 图标源文件
├── build/                    # 构建缓存（.gitignore）
└── dist/                     # 输出目录（.gitignore）
```

---

## 🧰 技术栈

| 组件 | 用途 | 版本 |
|------|------|------|
| PyQt6 | GUI 框架 | ≥6.0 |
| Matplotlib | 图表绘制 | ≥3.5 |
| SciPy | 统计分析（ANOVA, Tukey HSD） | ≥1.9 |
| NumPy | 数值计算 | ≥1.21 |

---

## ⚙️ 系统要求

| 平台 | 最低要求 |
|------|----------|
| Windows | Windows 10/11，64 位 |
| Linux | Ubuntu 20.04+，X11/Wayland |
| macOS | macOS 11+（需自行测试） |
| Python | 3.9 或更高 |
| 内存 | 4GB RAM（推荐 8GB） |
| 磁盘 | 500MB 可用空间 |

---

## 🤝 贡献指南

欢迎提交 Issue 和 Pull Request！

1. Fork 本仓库
2. 创建功能分支：`git checkout -b feature/amazing-feature`
3. 提交更改：`git commit -m 'Add amazing feature'`
4. 推送分支：`git push origin feature/amazing-feature`
5. 创建 Pull Request

---

## 📄 许可证

本项目采用 [MIT 许可证](LICENSE) 开源。

```
MIT License

Copyright (c) 2025 qPCR Analyzer Contributors

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.
```

---

## 🙏 致谢

- 计算方法参考：Livak KJ, Schmittgen TD. Analysis of relative gene expression data using real-time quantitative PCR and the 2^(-ΔΔCT) method. *Methods*. 2001;25(4):402-408.
- 界面设计灵感：Material Design Flat UI

---

## 📧 联系与反馈

如有问题或建议，欢迎通过以下方式联系：

- 提交 [GitHub Issue](../../issues)
- 发送邮件至：xiaoyuxiaofen@petalmail.com
- 作者：Dear BoDao

---

**Star ⭐ 本项目，如果它对你的研究有帮助！**
