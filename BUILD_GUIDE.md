# qPCR Analyzer - Windows 打包指南

## 方法1：自动打包（推荐）

双击运行 `build.bat` 脚本，它会自动完成所有步骤。

## 方法2：手动打包

如果自动打包失败，请按以下步骤手动操作：

### 步骤1：打开 CMD 或 PowerShell

进入项目文件夹：
```cmd
cd C:\Users\xiaoy\qpcr_analyzer
```

### 步骤2：安装依赖

```cmd
E:\forge\python.exe -m pip install -r requirements.txt
E:\forge\python.exe -m pip install pyinstaller
```

### 步骤3：执行打包命令

```cmd
E:\forge\python.exe -m PyInstaller --onefile --windowed ^
    --name qPCR_Analyzer ^
    --collect-all scipy ^
    --collect-all numpy ^
    --collect-all matplotlib ^
    --collect-all PyQt6 ^
    qpcr_analyzer.py
```

### 步骤4：运行

打包完成后，在 `dist` 文件夹中找到 `qPCR_Analyzer.exe`，双击即可运行。

## 常见问题

### 1. 打包后运行提示 "DLL load failed"
这是 scipy 的 Fortran 依赖问题。确保使用了 `--collect-all scipy` 参数。

### 2. 文件太大
单文件模式会包含所有依赖，体积约 200-400MB，这是正常的。

### 3. 杀毒软件误报
PyInstaller 打包的程序可能被部分杀毒软件误报，请添加信任。

### 4. 打包失败
- 确保网络连接正常（需要从 PyPI 下载依赖）
- 尝试使用管理员权限运行 CMD
- 清理之前失败的构建：`rmdir /s /q build dist`
