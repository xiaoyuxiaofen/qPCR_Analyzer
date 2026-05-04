#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
qPCR 2^-ΔΔCT 相对表达量分析软件 by Bodao
Author: Bodao--Make qPCR Great Again
Version: 1.2.0
"""

import sys
import numpy as np
from scipy import stats
from PyQt6.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout, QGridLayout,
    QTableWidget, QTableWidgetItem, QSplitter, QLabel,
    QPushButton, QComboBox, QDialog, QFormLayout, QSpinBox,
    QLineEdit, QMessageBox, QFileDialog, QHeaderView, QMenu,
    QColorDialog, QInputDialog
)
from PyQt6.QtCore import Qt, pyqtSignal
from PyQt6.QtGui import QColor, QAction

import matplotlib
matplotlib.use('QtAgg')
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.backends.backend_qtagg import NavigationToolbar2QT as NavigationToolbar
from matplotlib.figure import Figure
import matplotlib.pyplot as plt

# 设置中文字体
plt.rcParams['font.sans-serif'] = ['WenQuanYi Zen Hei', 'SimHei', 'DejaVu Sans']
plt.rcParams['axes.unicode_minus'] = False


class Calculator:
    """2^-ΔΔCT 计算核心"""
    
    @staticmethod
    def calculate_delta_ct(gene_cts, ref_cts):
        n = min(len(gene_cts), len(ref_cts))
        if n == 0:
            return []
        delta_cts = []
        for i in range(n):
            try:
                g = float(gene_cts[i])
                r = float(ref_cts[i])
                delta_cts.append(g - r)
            except (ValueError, TypeError):
                continue
        return delta_cts
    
    @staticmethod
    def calculate_relative_expression(data, control_group, ref_gene=None):
        if control_group not in data:
            return {}
        
        genes = list(data[control_group].keys())
        if len(genes) < 2:
            return {}
        
        # 如果未指定内参基因，使用第一个基因
        if ref_gene is None or ref_gene not in genes:
            ref_gene = genes[0]
        
        target_genes = [g for g in genes if g != ref_gene]
        
        results = {}
        
        for target_gene in target_genes:
            all_delta_cts = {}
            valid = True
            
            for group_name, group_data in data.items():
                if ref_gene not in group_data or target_gene not in group_data:
                    valid = False
                    break
                
                ref_cts = group_data[ref_gene]
                target_cts = group_data[target_gene]
                
                delta_cts = Calculator.calculate_delta_ct(target_cts, ref_cts)
                if len(delta_cts) < 3:
                    valid = False
                    break
                
                all_delta_cts[group_name] = delta_cts
            
            if not valid:
                continue
            
            control_delta_cts = all_delta_cts[control_group]
            control_mean_delta_ct = np.mean(control_delta_cts)
            
            gene_results = {}
            all_groups_data = []
            group_names_for_anova = []
            
            for group_name, delta_cts in all_delta_cts.items():
                delta_delta_cts = [dct - control_mean_delta_ct for dct in delta_cts]
                rel_exprs = [2 ** (-ddct) for ddct in delta_delta_cts]
                
                mean_val = np.mean(rel_exprs)
                std_val = np.std(rel_exprs, ddof=1) if len(rel_exprs) > 1 else 0
                
                gene_results[group_name] = {
                    'mean': mean_val,
                    'std': std_val,
                    'values': rel_exprs,
                    'n': len(rel_exprs)
                }
                
                all_groups_data.append(rel_exprs)
                group_names_for_anova.append(group_name)
            
            letters = {}
            if len(all_groups_data) >= 2 and all(len(g) >= 2 for g in all_groups_data):
                try:
                    if len(all_groups_data) == 2:
                        t_stat, p_value = stats.ttest_ind(all_groups_data[0], all_groups_data[1])
                        if p_value < 0.05:
                            letters[group_names_for_anova[0]] = 'a'
                            letters[group_names_for_anova[1]] = 'b'
                        else:
                            letters[group_names_for_anova[0]] = 'a'
                            letters[group_names_for_anova[1]] = 'a'
                    else:
                        f_stat, p_value = stats.f_oneway(*all_groups_data)
                        
                        if p_value < 0.05:
                            from scipy.stats import tukey_hsd
                            tukey_result = tukey_hsd(*all_groups_data)
                            
                            n_groups = len(all_groups_data)
                            group_letters = {g: [] for g in group_names_for_anova}
                            
                            current_letter = ord('a')
                            for i in range(n_groups):
                                gi = group_names_for_anova[i]
                                if not group_letters[gi]:
                                    group_letters[gi].append(chr(current_letter))
                                    current_letter += 1
                                
                                for j in range(i + 1, n_groups):
                                    gj = group_names_for_anova[j]
                                    pval = tukey_result.pvalue[i, j]
                                    if pval >= 0.05:
                                        if group_letters[gi]:
                                            if group_letters[gi][-1] not in group_letters[gj]:
                                                group_letters[gj].append(group_letters[gi][-1])
                            
                            for g in group_names_for_anova:
                                letters[g] = ''.join(group_letters[g]) if group_letters[g] else ''
                        else:
                            for g in group_names_for_anova:
                                letters[g] = 'a'
                except Exception:
                    pass
            
            for group_name in gene_results:
                gene_results[group_name]['letters'] = letters.get(group_name, '')
            
            results[target_gene] = gene_results
        
        return results


class GeneConfigDialog(QDialog):
    def __init__(self, gene_name="", n_reps=3, is_reference=False, parent=None):
        super().__init__(parent)
        self.setWindowTitle("配置基因")
        self.setMinimumWidth(300)
        
        layout = QFormLayout(self)
        
        self.name_edit = QLineEdit(gene_name)
        layout.addRow("基因名称:", self.name_edit)
        
        self.reps_spin = QSpinBox()
        self.reps_spin.setRange(3, 10)
        self.reps_spin.setValue(n_reps)
        layout.addRow("重复数:", self.reps_spin)
        
        self.ref_check = QLineEdit()
        self.ref_check.setText("是" if is_reference else "否")
        self.ref_check.setReadOnly(True)
        layout.addRow("是否为内参:", self.ref_check)
        
        btn_layout = QHBoxLayout()
        ok_btn = QPushButton("确定")
        ok_btn.clicked.connect(self.accept)
        cancel_btn = QPushButton("取消")
        cancel_btn.clicked.connect(self.reject)
        btn_layout.addWidget(ok_btn)
        btn_layout.addWidget(cancel_btn)
        layout.addRow(btn_layout)
    
    def get_data(self):
        return {
            'name': self.name_edit.text().strip(),
            'n_reps': self.reps_spin.value()
        }


class DataTableWidget(QWidget):
    data_changed = pyqtSignal()
    
    def __init__(self, parent=None):
        super().__init__(parent)
        self.genes = []
        self.groups = []
        self.control_group = None
        self.ref_gene = None
        
        self.setup_ui()
        
        # 默认数据
        self.add_gene("内参基因", 3, is_reference=True)
        self.add_gene("目的基因1", 3)
        
        self.add_group("对照组")
        self.add_group("处理组1")
        self.add_group("处理组2")
        # 默认第一列为对照组
        if self.groups:
            self.set_control_group(self.groups[0])
        # 默认第一个基因为内参基因
        if self.genes:
            self.set_ref_gene(self.genes[0]['name'])
    
    def setup_ui(self):
        layout = QVBoxLayout(self)
        
        # 基因操作工具栏
        gene_toolbar = QHBoxLayout()
        gene_toolbar.addWidget(QLabel("<b>基因:</b>"))
        
        self.add_gene_btn = QPushButton("+ 添加")
        self.add_gene_btn.clicked.connect(self.on_add_gene)
        gene_toolbar.addWidget(self.add_gene_btn)
        
        self.del_gene_btn = QPushButton("- 删除")
        self.del_gene_btn.clicked.connect(self.on_del_gene)
        gene_toolbar.addWidget(self.del_gene_btn)
        
        self.edit_gene_btn = QPushButton("✎ 编辑")
        self.edit_gene_btn.clicked.connect(self.on_edit_gene_name)
        gene_toolbar.addWidget(self.edit_gene_btn)
        
        self.edit_gene_reps_btn = QPushButton("# 修改重复数")
        self.edit_gene_reps_btn.clicked.connect(self.on_edit_gene_reps)
        gene_toolbar.addWidget(self.edit_gene_reps_btn)
        
        gene_toolbar.addSpacing(20)
        
        gene_toolbar.addWidget(QLabel("内参基因:"))
        self.ref_gene_combo = QComboBox()
        self.ref_gene_combo.currentTextChanged.connect(self.on_ref_gene_changed)
        gene_toolbar.addWidget(self.ref_gene_combo)
        
        gene_toolbar.addStretch()
        layout.addLayout(gene_toolbar)
        
        # 分组操作工具栏
        group_toolbar = QHBoxLayout()
        group_toolbar.addWidget(QLabel("<b>分组:</b>"))
        
        add_group_btn = QPushButton("+ 添加")
        add_group_btn.clicked.connect(self.on_add_group)
        group_toolbar.addWidget(add_group_btn)
        
        del_group_btn = QPushButton("- 删除")
        del_group_btn.clicked.connect(self.on_del_group)
        group_toolbar.addWidget(del_group_btn)
        
        edit_group_btn = QPushButton("✎ 编辑")
        edit_group_btn.clicked.connect(self.on_edit_group_name)
        group_toolbar.addWidget(edit_group_btn)
        
        group_toolbar.addSpacing(20)
        
        group_toolbar.addWidget(QLabel("对照组:"))
        self.control_combo = QComboBox()
        self.control_combo.currentTextChanged.connect(self.on_control_changed)
        group_toolbar.addWidget(self.control_combo)
        
        group_toolbar.addStretch()
        layout.addLayout(group_toolbar)
        
        # 表格
        self.table = QTableWidget()
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Interactive)
        self.table.verticalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Interactive)
        self.table.verticalHeader().setDefaultSectionSize(45)
        self.table.itemChanged.connect(self.on_item_changed)
        
        layout.addWidget(self.table)
    
    def show_context_menu(self, position):
        """表格区域右键菜单"""
        menu = QMenu()
        
        col = self.table.columnAt(position.x())
        if col >= 0:
            group_name = self.table.horizontalHeaderItem(col).text()
            edit_action = menu.addAction(f"编辑分组: {group_name}")
            edit_action.triggered.connect(lambda: self.on_edit_group(col))
        
        menu.exec(self.table.viewport().mapToGlobal(position))
    
    def show_header_context_menu(self, position):
        """表头右键菜单"""
        menu = QMenu()
        
        col = self.table.horizontalHeader().logicalIndexAt(position.x())
        if col >= 0 and col < self.table.columnCount():
            group_name = self.table.horizontalHeaderItem(col).text()
            edit_action = menu.addAction(f"编辑分组: {group_name}")
            edit_action.triggered.connect(lambda: self.on_edit_group(col))
            
            menu.addSeparator()
            
            set_control_action = menu.addAction(f"设为对照组")
            set_control_action.triggered.connect(lambda: self.set_control_group(group_name))
        
        menu.exec(self.table.horizontalHeader().mapToGlobal(position))
    
    def on_edit_group(self, col):
        if col < 0 or col >= self.table.columnCount():
            return
        header_item = self.table.horizontalHeaderItem(col)
        if not header_item:
            return
        
        old_name = header_item.text()
        new_name, ok = QInputDialog.getText(self, "编辑分组", "分组名称:", text=old_name)
        if ok and new_name.strip():
            new_name = new_name.strip()
            if old_name in self.groups:
                idx = self.groups.index(old_name)
                self.groups[idx] = new_name
            self.table.setHorizontalHeaderItem(col, QTableWidgetItem(new_name))
            if self.control_group == old_name:
                self.control_group = new_name
                self.update_control_combo()
            self.data_changed.emit()
    
    def update_table_structure(self):
        """更新表格结构：列为分组，行为基因-重复"""
        self.table.blockSignals(True)
        
        # 保存现有数据
        old_data = {}
        for row in range(self.table.rowCount()):
            row_header = self.table.verticalHeaderItem(row)
            row_key = row_header.text() if row_header else f"行{row}"
            old_data[row_key] = {}
            for col in range(self.table.columnCount()):
                header_item = self.table.horizontalHeaderItem(col)
                if header_item:
                    col_name = header_item.text()
                    item = self.table.item(row, col)
                    if item and item.text().strip():
                        old_data[row_key][col_name] = item.text().strip()
        
        # 设置列数：分组数
        total_cols = len(self.groups)
        self.table.setColumnCount(total_cols)
        
        # 设置列头
        for i, group in enumerate(self.groups):
            self.table.setHorizontalHeaderItem(i, QTableWidgetItem(group))
        
        # 设置行数：每个基因的重复数之和
        total_rows = sum(g['n_reps'] for g in self.genes)
        self.table.setRowCount(total_rows)
        
        # 设置行头（基因名-重复号）
        row = 0
        for gene in self.genes:
            for rep in range(gene['n_reps']):
                header_text = f"{gene['name']}-{rep+1}"
                self.table.setVerticalHeaderItem(row, QTableWidgetItem(header_text))
                row += 1
        
        # 恢复数据
        row = 0
        for gene in self.genes:
            for rep in range(gene['n_reps']):
                row_key = f"{gene['name']}-{rep+1}"
                if row_key in old_data:
                    for col in range(self.table.columnCount()):
                        header_item = self.table.horizontalHeaderItem(col)
                        if header_item:
                            col_name = header_item.text()
                            if col_name in old_data[row_key]:
                                self.table.setItem(row, col, QTableWidgetItem(old_data[row_key][col_name]))
                row += 1
        
        # 初始化空单元格
        for row in range(self.table.rowCount()):
            for col in range(self.table.columnCount()):
                if not self.table.item(row, col):
                    self.table.setItem(row, col, QTableWidgetItem(""))
        
        # 更新内参基因下拉框
        self.update_ref_gene_combo()
        
        self.table.blockSignals(False)
        self.data_changed.emit()
    
    def add_gene(self, name, n_reps, is_reference=False):
        if is_reference and self.genes:
            self.genes.insert(0, {'name': name, 'n_reps': n_reps})
        else:
            self.genes.append({'name': name, 'n_reps': n_reps})
        
        self.update_table_structure()
        self.update_ref_gene_combo()
    
    def on_add_gene(self):
        dialog = GeneConfigDialog("目的基因" + str(len(self.genes)), 3)
        if dialog.exec() == QDialog.DialogCode.Accepted:
            data = dialog.get_data()
            if data['name']:
                self.add_gene(data['name'], data['n_reps'])
    
    def on_edit_gene_name(self):
        """编辑基因名称"""
        if not self.genes:
            return
        
        gene_names = [g['name'] for g in self.genes]
        name, ok = QInputDialog.getItem(self, "编辑基因", "选择要编辑的基因:", gene_names, 0, False)
        if ok and name:
            for i, gene in enumerate(self.genes):
                if gene['name'] == name:
                    new_name, ok = QInputDialog.getText(self, "修改基因名", "新名称:", text=name)
                    if ok and new_name.strip() and new_name.strip() != name:
                        gene['name'] = new_name.strip()
                        self.update_table_structure()
                    break
    
    def on_edit_gene_reps(self):
        """修改基因重复数"""
        if not self.genes:
            return
        
        gene_names = [g['name'] for g in self.genes]
        name, ok = QInputDialog.getItem(self, "修改重复数", "选择要修改的基因:", gene_names, 0, False)
        if ok and name:
            for i, gene in enumerate(self.genes):
                if gene['name'] == name:
                    dialog = GeneConfigDialog(gene['name'], gene['n_reps'], is_reference=(i == 0))
                    if dialog.exec() == QDialog.DialogCode.Accepted:
                        data = dialog.get_data()
                        if data['n_reps'] != gene['n_reps']:
                            gene['n_reps'] = data['n_reps']
                            self.update_table_structure()
                    break
    
    def on_edit_group_name(self):
        """编辑分组名称"""
        if not self.groups:
            return
        
        group_names = self.groups.copy()
        name, ok = QInputDialog.getItem(self, "编辑分组", "选择要编辑的分组:", group_names, 0, False)
        if ok and name:
            for i, group in enumerate(self.groups):
                if group == name:
                    new_name, ok = QInputDialog.getText(self, "修改分组名", "新名称:", text=name)
                    if ok and new_name.strip() and new_name.strip() != name:
                        # 更新groups列表
                        self.groups[i] = new_name.strip()
                        # 更新表头
                        self.table.setHorizontalHeaderItem(i, QTableWidgetItem(new_name.strip()))
                        # 如果这是对照组，更新对照组变量
                        if self.control_group == name:
                            self.control_group = new_name.strip()
                        # 更新下拉框（所有分组名称）
                        self.update_control_combo()
                        self.data_changed.emit()
                    break
    
    def on_del_gene(self):
        if len(self.genes) <= 1:
            QMessageBox.warning(self, "警告", "至少保留一个基因（内参基因）！")
            return
        
        gene_names = [g['name'] for g in self.genes[1:]]
        if not gene_names:
            return
        
        name, ok = QInputDialog.getItem(self, "删除基因", "选择要删除的基因:", gene_names, 0, False)
        if ok and name:
            for i, gene in enumerate(self.genes):
                if gene['name'] == name and i > 0:
                    del self.genes[i]
                    break
            self.update_table_structure()
    
    def add_group(self, name=""):
        if not name:
            name = f"组{len(self.groups)+1}"
        
        self.groups.append(name)
        self.update_table_structure()
        self.update_control_combo()
    
    def on_add_group(self):
        name, ok = QInputDialog.getText(self, "添加分组", "分组名称:", text=f"组{len(self.groups)+1}")
        if ok and name.strip():
            self.add_group(name.strip())
    
    def on_del_group(self):
        if len(self.groups) <= 1:
            QMessageBox.warning(self, "警告", "至少保留一个分组！")
            return
        
        group_names = self.groups.copy()
        name, ok = QInputDialog.getItem(self, "删除分组", "选择要删除的分组:", group_names, 0, False)
        if ok and name:
            if name in self.groups:
                self.groups.remove(name)
            
            if self.control_group == name:
                self.control_group = None
                if self.groups:
                    self.set_control_group(self.groups[0])
            
            self.update_table_structure()
            self.update_control_combo()
    
    def update_control_combo(self):
        self.control_combo.blockSignals(True)
        current = self.control_combo.currentText()
        self.control_combo.clear()
        
        for group in self.groups:
            self.control_combo.addItem(group)
        
        if current:
            index = self.control_combo.findText(current)
            if index >= 0:
                self.control_combo.setCurrentIndex(index)
        
        self.control_combo.blockSignals(False)
    
    def set_control_group(self, group_name):
        self.control_group = group_name
        index = self.control_combo.findText(group_name)
        if index >= 0:
            self.control_combo.setCurrentIndex(index)
        self.data_changed.emit()
    
    def on_control_changed(self, text):
        if text:
            self.control_group = text
            self.data_changed.emit()
    
    def update_ref_gene_combo(self):
        """更新内参基因下拉框"""
        self.ref_gene_combo.blockSignals(True)
        current = self.ref_gene_combo.currentText()
        self.ref_gene_combo.clear()
        
        for gene in self.genes:
            self.ref_gene_combo.addItem(gene['name'])
        
        if current:
            index = self.ref_gene_combo.findText(current)
            if index >= 0:
                self.ref_gene_combo.setCurrentIndex(index)
        
        self.ref_gene_combo.blockSignals(False)
    
    def set_ref_gene(self, gene_name):
        """设置内参基因"""
        self.ref_gene = gene_name
        index = self.ref_gene_combo.findText(gene_name)
        if index >= 0:
            self.ref_gene_combo.setCurrentIndex(index)
        self.data_changed.emit()
    
    def on_ref_gene_changed(self, text):
        """内参基因改变"""
        if text:
            self.ref_gene = text
            self.data_changed.emit()
    
    def get_ref_gene(self):
        """获取当前内参基因"""
        return self.ref_gene
    
    def on_item_changed(self, item):
        self.data_changed.emit()
    
    def get_data(self):
        """获取所有数据"""
        data = {}
        
        for col in range(self.table.columnCount()):
            header_item = self.table.horizontalHeaderItem(col)
            if not header_item:
                continue
            
            group_name = header_item.text().strip()
            if not group_name:
                continue
            
            data[group_name] = {}
        
        row = 0
        for gene in self.genes:
            gene_name = gene['name']
            
            for rep in range(gene['n_reps']):
                for col in range(self.table.columnCount()):
                    header_item = self.table.horizontalHeaderItem(col)
                    if not header_item:
                        continue
                    
                    group_name = header_item.text().strip()
                    if group_name not in data:
                        continue
                    
                    if gene_name not in data[group_name]:
                        data[group_name][gene_name] = []
                    
                    item = self.table.item(row, col)
                    if item:
                        text = item.text().strip()
                        if text:
                            try:
                                data[group_name][gene_name].append(float(text))
                            except ValueError:
                                pass
                
                row += 1
        
        return data
    
    def get_control_group(self):
        return self.control_group
    
    def keyPressEvent(self, event):
        if event.modifiers() == Qt.KeyboardModifier.ControlModifier and event.key() == Qt.Key.Key_V:
            self.paste_from_clipboard()
        else:
            super().keyPressEvent(event)
    
    def paste_from_clipboard(self):
        from PyQt6.QtWidgets import QApplication
        clipboard = QApplication.clipboard()
        text = clipboard.text()
        
        if not text:
            return
        
        lines = text.strip().split('\n')
        
        current_item = self.table.currentItem()
        if not current_item:
            start_row = 0
            start_col = 0
        else:
            start_row = self.table.currentRow()
            start_col = self.table.currentColumn()
        
        self.table.blockSignals(True)
        
        for i, line in enumerate(lines):
            values = line.split('\t')
            for j, value in enumerate(values):
                row = start_row + i
                col = start_col + j
                
                if row < self.table.rowCount() and col < self.table.columnCount() and col >= 0:
                    item = self.table.item(row, col)
                    if not item:
                        item = QTableWidgetItem()
                        self.table.setItem(row, col, item)
                    item.setText(value.strip())
        
        self.table.blockSignals(False)
        self.data_changed.emit()


class ResultsTableWidget(QWidget):
    """计算结果展示表格"""
    
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setup_ui()
    
    def setup_ui(self):
        layout = QVBoxLayout(self)
        layout.addWidget(QLabel("<b>计算结果</b>"))
        
        self.table = QTableWidget()
        self.table.setColumnCount(0)
        self.table.setRowCount(0)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Interactive)
        self.table.verticalHeader().setSectionResizeMode(QHeaderView.ResizeMode.Fixed)
        self.table.setEditTriggers(QTableWidget.EditTrigger.NoEditTriggers)
        
        layout.addWidget(self.table)
    
    def update_results(self, results, groups):
        """更新计算结果表格"""
        if not results:
            self.table.setRowCount(0)
            self.table.setColumnCount(0)
            return
        
        self.table.blockSignals(True)
        
        # 表头：分组名
        self.table.setColumnCount(len(groups))
        for i, group in enumerate(groups):
            self.table.setHorizontalHeaderItem(i, QTableWidgetItem(group))
        
        # 行：每个基因的均值和标准差
        n_genes = len(results)
        self.table.setRowCount(n_genes * 2)
        
        row = 0
        for gene_name, gene_data in results.items():
            # 均值行
            self.table.setVerticalHeaderItem(row, QTableWidgetItem(f"{gene_name} (均值)"))
            for col, group in enumerate(groups):
                if group in gene_data:
                    mean_val = gene_data[group]['mean']
                    item = QTableWidgetItem(f"{mean_val:.4f}")
                    self.table.setItem(row, col, item)
            row += 1
            
            # 标准差行
            self.table.setVerticalHeaderItem(row, QTableWidgetItem(f"{gene_name} (标准差)"))
            for col, group in enumerate(groups):
                if group in gene_data:
                    std_val = gene_data[group]['std']
                    item = QTableWidgetItem(f"{std_val:.4f}")
                    self.table.setItem(row, col, item)
            row += 1
        
        self.table.blockSignals(False)


class PlotSettingsWidget(QWidget):
    """图表设置面板"""
    settings_changed = pyqtSignal()
    save_requested = pyqtSignal(str)
    
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setup_ui()
    
    def setup_ui(self):
        layout = QVBoxLayout(self)
        layout.addWidget(QLabel("<b>图片编辑选项</b>"))
        
        # 创建网格布局
        grid = QGridLayout()
        row = 0
        
        # 图片标题
        grid.addWidget(QLabel("图片标题:"), row, 0)
        self.chart_title_edit = QLineEdit()
        self.chart_title_edit.setPlaceholderText("留空则不显示总标题")
        self.chart_title_edit.textChanged.connect(self.on_settings_changed)
        grid.addWidget(self.chart_title_edit, row, 1)
        row += 1
        
        # X轴标题
        grid.addWidget(QLabel("X轴标题:"), row, 0)
        self.x_title_edit = QLineEdit()
        self.x_title_edit.setPlaceholderText("默认使用分组名")
        self.x_title_edit.textChanged.connect(self.on_settings_changed)
        grid.addWidget(self.x_title_edit, row, 1)
        row += 1
        
        # Y轴标题
        grid.addWidget(QLabel("Y轴标题:"), row, 0)
        self.y_title_edit = QLineEdit("Relative Expression (2^-ΔΔCT)")
        self.y_title_edit.textChanged.connect(self.on_settings_changed)
        grid.addWidget(self.y_title_edit, row, 1)
        row += 1
        
        # 图片宽度
        grid.addWidget(QLabel("图片宽度:"), row, 0)
        self.width_spin = QSpinBox()
        self.width_spin.setRange(4, 20)
        self.width_spin.setValue(8)
        self.width_spin.setSuffix(" 英寸")
        self.width_spin.valueChanged.connect(self.on_settings_changed)
        grid.addWidget(self.width_spin, row, 1)
        row += 1
        
        # 图片高度
        grid.addWidget(QLabel("图片高度:"), row, 0)
        self.height_spin = QSpinBox()
        self.height_spin.setRange(3, 15)
        self.height_spin.setValue(6)
        self.height_spin.setSuffix(" 英寸")
        self.height_spin.valueChanged.connect(self.on_settings_changed)
        grid.addWidget(self.height_spin, row, 1)
        row += 1
        
        # X轴标签旋转角度
        grid.addWidget(QLabel("X轴角度:"), row, 0)
        self.rotation_spin = QSpinBox()
        self.rotation_spin.setRange(0, 90)
        self.rotation_spin.setValue(45)
        self.rotation_spin.setSuffix("°")
        self.rotation_spin.valueChanged.connect(self.on_settings_changed)
        grid.addWidget(self.rotation_spin, row, 1)
        row += 1
        
        # 显示数值
        grid.addWidget(QLabel("显示数值:"), row, 0)
        self.show_values_check = QComboBox()
        self.show_values_check.addItems(["是", "否"])
        self.show_values_check.setCurrentIndex(0)
        self.show_values_check.currentTextChanged.connect(self.on_settings_changed)
        grid.addWidget(self.show_values_check, row, 1)
        row += 1
        
        # 黑色边框
        grid.addWidget(QLabel("黑色边框:"), row, 0)
        self.black_border_check = QComboBox()
        self.black_border_check.addItems(["是", "否"])
        self.black_border_check.setCurrentIndex(0)
        self.black_border_check.currentTextChanged.connect(self.on_settings_changed)
        grid.addWidget(self.black_border_check, row, 1)
        row += 1
        
        # DPI设置
        grid.addWidget(QLabel("输出DPI:"), row, 0)
        self.dpi_spin = QSpinBox()
        self.dpi_spin.setRange(72, 600)
        self.dpi_spin.setValue(300)
        self.dpi_spin.setSingleStep(50)
        self.dpi_spin.setSuffix(" dpi")
        grid.addWidget(self.dpi_spin, row, 1)
        row += 1
        
        # 保存格式
        grid.addWidget(QLabel("保存格式:"), row, 0)
        self.format_combo = QComboBox()
        self.format_combo.addItems(["PNG", "PDF", "SVG"])
        grid.addWidget(self.format_combo, row, 1)
        row += 1
        
        layout.addLayout(grid)
        
        # 按钮
        btn_layout = QHBoxLayout()
        
        self.color_btn = QPushButton("调整颜色")
        self.color_btn.clicked.connect(self.on_adjust_colors)
        btn_layout.addWidget(self.color_btn)
        
        self.save_btn = QPushButton("保存图片")
        self.save_btn.clicked.connect(self.on_save_clicked)
        btn_layout.addWidget(self.save_btn)
        
        btn_layout.addStretch()
        layout.addLayout(btn_layout)
        
        layout.addStretch()
    
    def on_settings_changed(self):
        self.settings_changed.emit()
    
    def on_adjust_colors(self):
        self.settings_changed.emit()
    
    def on_save_clicked(self):
        fmt = self.format_combo.currentText().lower()
        self.save_requested.emit(fmt)
    
    def get_settings(self):
        """获取当前设置"""
        return {
            'chart_title': self.chart_title_edit.text() or None,
            'x_title': self.x_title_edit.text() or None,
            'y_title': self.y_title_edit.text() or None,
            'width': self.width_spin.value(),
            'height': self.height_spin.value(),
            'rotation': self.rotation_spin.value(),
            'show_values': self.show_values_check.currentText() == "是",
            'black_border': self.black_border_check.currentText() == "是",
            'dpi': self.dpi_spin.value(),
        }


class PlotCanvas(QWidget):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.colors = {}
        self.results = {}
        self.groups = []
        self.settings = {}
        
        self.setup_ui()
    
    def setup_ui(self):
        layout = QVBoxLayout(self)
        
        self.figure = Figure(figsize=(8, 6), dpi=100)
        self.canvas = FigureCanvas(self.figure)
        self.canvas.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.canvas.customContextMenuRequested.connect(self.show_canvas_menu)
        self.canvas.mpl_connect('button_press_event', self.on_bar_click)
        
        self.toolbar = NavigationToolbar(self.canvas, self)
        
        layout.addWidget(self.toolbar)
        layout.addWidget(self.canvas)
    
    def show_canvas_menu(self, position):
        menu = QMenu()
        
        save_png = menu.addAction("保存为 PNG")
        save_png.triggered.connect(lambda: self.save_figure('png'))
        
        save_pdf = menu.addAction("保存为 PDF")
        save_pdf.triggered.connect(lambda: self.save_figure('pdf'))
        
        save_svg = menu.addAction("保存为 SVG")
        save_svg.triggered.connect(lambda: self.save_figure('svg'))
        
        menu.addSeparator()
        
        refresh = menu.addAction("刷新图表")
        refresh.triggered.connect(self.plot)
        
        menu.exec(self.canvas.mapToGlobal(position))
    
    def save_figure(self, fmt):
        filters = {
            'png': 'PNG 图片 (*.png)',
            'pdf': 'PDF 文档 (*.pdf)',
            'svg': 'SVG 矢量图 (*.svg)'
        }
        
        file_path, _ = QFileDialog.getSaveFileName(
            self, f"保存为 {fmt.upper()}", "", filters[fmt]
        )
        
        if file_path:
            if not file_path.endswith(f'.{fmt}'):
                file_path += f'.{fmt}'
            # 获取 DPI 设置（仅对 PNG 和 PDF 有效）
            dpi = self.settings.get('dpi', 300) if self.settings else 300
            width = self.settings.get('width', 8) if self.settings else 8
            height = self.settings.get('height', 6) if self.settings else 6
            # 保存时临时设置 figure 大小
            orig_size = self.figure.get_size_inches()
            self.figure.set_size_inches(width, height)
            self.figure.savefig(file_path, format=fmt, dpi=dpi, bbox_inches='tight')
            self.figure.set_size_inches(orig_size)  # 恢复原大小
            QMessageBox.information(self, "成功", f"图片已保存到:\n{file_path}")
    
    def on_bar_click(self, event):
        """点击柱子时改变该分组的颜色"""
        if event.inaxes and event.button == 1:  # 左键点击
            ax = event.inaxes
            x = event.xdata
            
            if x is None:
                return
            
            bars = [child for child in ax.get_children() if isinstance(child, plt.Rectangle) and child.get_width() < 1.0]
            if not bars:
                return
            
            nearest_bar = None
            min_dist = float('inf')
            for bar in bars:
                bar_x = bar.get_x() + bar.get_width() / 2
                dist = abs(x - bar_x)
                if dist < min_dist:
                    min_dist = dist
                    nearest_bar = bar
            
            if nearest_bar is None or min_dist > 0.5:
                return
            
            bar_x = nearest_bar.get_x() + nearest_bar.get_width() / 2
            group_idx = int(round(bar_x))
            
            if group_idx < 0 or group_idx >= len(self.groups):
                return
            
            group_name = self.groups[group_idx]
            current_color = self.colors.get(group_name, '#4472C4')
            color = QColorDialog.getColor(QColor(current_color), self, f"选择 {group_name} 的颜色")
            
            if color.isValid():
                self.colors[group_name] = color.name()
                self.plot()
    
    def on_adjust_colors(self):
        if not self.results or not self.groups:
            return
        
        group_names = self.groups.copy()
        if not group_names:
            return
        
        name, ok = QInputDialog.getItem(self, "选择分组", "选择要调整颜色的分组:", group_names, 0, False)
        if ok and name:
            current_color = self.colors.get(name, '#4472C4')
            color = QColorDialog.getColor(QColor(current_color), self, "选择颜色")
            if color.isValid():
                self.colors[name] = color.name()
                self.plot()
    
    def set_data(self, results, groups, settings=None):
        self.results = results
        self.groups = groups
        if settings:
            self.settings = settings
        
        default_colors = ['#4472C4', '#ED7D31', '#A5A5A5', '#FFC000', '#5B9BD5', '#70AD47', '#264478', '#9E480E']
        for i, group in enumerate(groups):
            if group not in self.colors:
                self.colors[group] = default_colors[i % len(default_colors)]
        
        self.plot()
    
    def plot(self):
        self.figure.clf()
        
        if not self.results or not self.groups:
            ax = self.figure.add_subplot(111)
            ax.text(0.5, 0.5, 'Please enter data', ha='center', va='center', fontsize=16)
            ax.set_xlim(0, 1)
            ax.set_ylim(0, 1)
            ax.axis('off')
            self.canvas.draw_idle()
            return
        
        n_genes = len(self.results)
        if n_genes == 0:
            return
        
        # 获取设置
        rotation = self.settings.get('rotation', 45) if self.settings else 45
        show_values = self.settings.get('show_values', True) if self.settings else True
        black_border = self.settings.get('black_border', True) if self.settings else True
        x_title = self.settings.get('x_title') if self.settings else None
        y_title = self.settings.get('y_title', 'Relative Expression (2^-ΔΔCT)') if self.settings else 'Relative Expression (2^-ΔΔCT)'
        chart_title = self.settings.get('chart_title') if self.settings else None
        
        # 创建子图，使用 subplots 更好地控制布局
        if n_genes == 1:
            ax = self.figure.add_subplot(111)
            axes = [ax]
        else:
            axes = []
            for i in range(n_genes):
                ax = self.figure.add_subplot(1, n_genes, i + 1)
                axes.append(ax)
        
        # 多基因时，设置总标题（显示在 figure 顶部）
        if n_genes > 1 and chart_title:
            self.figure.suptitle(chart_title, fontsize=14, fontweight='bold')
        
        for ax_idx, (gene_name, gene_data) in enumerate(self.results.items()):
            ax = axes[ax_idx]
            
            means = []
            stds = []
            letters = []
            valid_groups = []
            bar_colors = []
            
            for group in self.groups:
                if group in gene_data:
                    means.append(gene_data[group]['mean'])
                    stds.append(gene_data[group]['std'])
                    letters.append(gene_data[group].get('letters', ''))
                    valid_groups.append(group)
                    bar_colors.append(self.colors.get(group, '#4472C4'))
            
            if not means:
                continue
            
            x = np.arange(len(valid_groups))
            bar_width = 0.6
            
            # 设置边框
            edgecolor = 'black' if black_border else 'none'
            linewidth = 0.5 if black_border else 0
            
            bars = ax.bar(x, means, bar_width, color=bar_colors, edgecolor=edgecolor, linewidth=linewidth)
            
            ax.errorbar(x, means, yerr=stds, fmt='none', color='black', capsize=3, capthick=1)
            
            for i, (bar, letter) in enumerate(zip(bars, letters)):
                if letter:
                    height = bar.get_height()
                    ax.text(bar.get_x() + bar.get_width()/2., height + stds[i],
                           letter, ha='center', va='bottom', fontsize=10, fontweight='bold')
            
            # 设置轴标题
            if y_title:
                ax.set_ylabel(y_title, fontsize=10)
            
            # 设置子图标题
            # 单基因时：如果用户设置了 chart_title，使用 chart_title；否则使用基因名
            # 多基因时：始终使用基因名
            if n_genes == 1:
                title = chart_title if chart_title else gene_name
                ax.set_title(title, fontsize=12, fontweight='bold')
            else:
                ax.set_title(gene_name, fontsize=12, fontweight='bold')
            
            # 设置X轴标签
            if x_title:
                ax.set_xlabel(x_title, fontsize=10)
            
            ax.set_xticks(x)
            ax.set_xticklabels(valid_groups, rotation=rotation, ha='right')
            ax.axhline(y=1, color='gray', linestyle='--', alpha=0.5)
            ax.set_ylim(bottom=0)
            
            # 显示数值
            if show_values:
                for bar, mean, std in zip(bars, means, stds):
                    height = bar.get_height()
                    ax.text(bar.get_x() + bar.get_width()/2., height/2,
                           f'{mean:.2f}', ha='center', va='center', fontsize=8, color='white')
        
        # 添加总图例（多基因时放在底部）
        if n_genes > 1:
            handles = [plt.Rectangle((0,0),1,1, color=self.colors.get(g, '#4472C4')) 
                      for g in self.groups if g in self.colors]
            valid_labels = [g for g in self.groups if g in self.colors]
            if handles:
                self.figure.legend(handles, valid_labels, 
                                 loc='upper center', bbox_to_anchor=(0.5, 0.02),
                                 ncol=min(len(handles), 4), frameon=False, fontsize=9)
        
        # 使用 tight_layout 自动调整布局，防止标签被截断
        try:
            if n_genes > 1:
                self.figure.tight_layout(rect=[0, 0.03, 1, 0.96 if chart_title else 1])
            else:
                self.figure.tight_layout(rect=[0, 0, 1, 0.96 if chart_title else 1])
        except Exception:
            pass
        
        self.canvas.draw_idle()


class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("qPCR 2^-ΔΔCT Relative Expression Analysis by Bodao--Make qPCR Great Again")
        self.setMinimumSize(1200, 800)
        
        self.setup_ui()
    
    def setup_ui(self):
        central_widget = QWidget()
        self.setCentralWidget(central_widget)
        
        layout = QHBoxLayout(central_widget)
        
        # 主分割器：左右分割
        main_splitter = QSplitter(Qt.Orientation.Horizontal)
        main_splitter.setStyleSheet("""
            QSplitter::handle {
                background-color: #cccccc;
                border: 1px solid #999999;
            }
            QSplitter::handle:horizontal {
                width: 6px;
            }
            QSplitter::handle:vertical {
                height: 6px;
            }
            QSplitter::handle:hover {
                background-color: #0078d4;
            }
        """)
        
        # 左侧面板：上下分割
        left_widget = QWidget()
        left_layout = QVBoxLayout(left_widget)
        left_layout.setContentsMargins(0, 0, 0, 0)
        
        left_splitter = QSplitter(Qt.Orientation.Vertical)
        left_splitter.setStyleSheet("""
            QSplitter::handle {
                background-color: #cccccc;
                border: 1px solid #999999;
            }
            QSplitter::handle:horizontal {
                width: 6px;
            }
            QSplitter::handle:vertical {
                height: 6px;
            }
            QSplitter::handle:hover {
                background-color: #0078d4;
            }
        """)
        
        # 上半部分：数据输入
        input_widget = QWidget()
        input_layout = QVBoxLayout(input_widget)
        input_layout.addWidget(QLabel("<b>数据输入</b>"))
        
        self.data_table = DataTableWidget()
        self.data_table.data_changed.connect(self.on_data_changed)
        input_layout.addWidget(self.data_table)
        
        help_text = QLabel(
            "<b>使用说明:</b><br>"
            "1. 行=基因-重复，列=分组<br>"
            "2. 可直接从Excel粘贴数据<br>"
            "3. 选择对照组后自动计算"
        )
        help_text.setStyleSheet("background-color: #f0f0f0; padding: 10px; border-radius: 5px;")
        input_layout.addWidget(help_text)
        
        left_splitter.addWidget(input_widget)
        
        # 下半部分：计算结果
        self.results_table = ResultsTableWidget()
        left_splitter.addWidget(self.results_table)
        
        # 设置上下比例
        left_splitter.setSizes([400, 200])
        
        left_layout.addWidget(left_splitter)
        main_splitter.addWidget(left_widget)
        
        # 右侧：上下分割
        right_widget = QWidget()
        right_layout = QVBoxLayout(right_widget)
        right_layout.setContentsMargins(0, 0, 0, 0)
        
        right_splitter = QSplitter(Qt.Orientation.Vertical)
        right_splitter.setStyleSheet("""
            QSplitter::handle {
                background-color: #cccccc;
                border: 1px solid #999999;
            }
            QSplitter::handle:horizontal {
                width: 6px;
            }
            QSplitter::handle:vertical {
                height: 6px;
            }
            QSplitter::handle:hover {
                background-color: #0078d4;
            }
        """)
        
        # 上半部分：图片编辑选项
        self.plot_settings = PlotSettingsWidget()
        self.plot_settings.settings_changed.connect(self.on_plot_settings_changed)
        self.plot_settings.save_requested.connect(self.on_plot_save_requested)
        right_splitter.addWidget(self.plot_settings)
        
        # 下半部分：图表展示
        chart_widget = QWidget()
        chart_layout = QVBoxLayout(chart_widget)
        chart_layout.addWidget(QLabel("<b>图表展示</b>"))
        
        self.plot_canvas = PlotCanvas()
        chart_layout.addWidget(self.plot_canvas)
        right_splitter.addWidget(chart_widget)
        
        # 设置上下比例
        right_splitter.setSizes([300, 500])
        
        right_layout.addWidget(right_splitter)
        main_splitter.addWidget(right_widget)
        
        main_splitter.setSizes([500, 700])
        
        layout.addWidget(main_splitter)
        
        # 菜单栏
        menubar = self.menuBar()
        file_menu = menubar.addMenu("文件")
        
        export_action = QAction("导出数据与结果(CSV)", self)
        export_action.triggered.connect(self.on_export_all)
        file_menu.addAction(export_action)
        
        file_menu.addSeparator()
        
        save_action = QAction("保存图片", self)
        save_action.triggered.connect(self.on_save_image)
        file_menu.addAction(save_action)
        
        exit_action = QAction("退出", self)
        exit_action.triggered.connect(self.close)
        file_menu.addAction(exit_action)
        
        help_menu = menubar.addMenu("帮助")
        about_action = QAction("关于", self)
        about_action.triggered.connect(self.on_about)
        help_menu.addAction(about_action)
    
    def on_data_changed(self):
        data = self.data_table.get_data()
        control_group = self.data_table.get_control_group()
        
        if not data or not control_group:
            return
        
        valid = True
        for group_name, group_data in data.items():
            if len(group_data) < 2:
                valid = False
                break
            for gene_name, cts in group_data.items():
                if len(cts) < 3:
                    valid = False
                    break
        
        if not valid:
            return
        
        ref_gene = self.data_table.get_ref_gene()
        results = Calculator.calculate_relative_expression(data, control_group, ref_gene)
        groups = self.data_table.groups.copy()
        
        # 更新计算结果表格
        self.results_table.update_results(results, groups)
        
        # 获取图表设置并更新图表
        settings = self.plot_settings.get_settings()
        self.plot_canvas.set_data(results, groups, settings)
    
    def on_plot_settings_changed(self):
        """图表设置改变时重新渲染"""
        data = self.data_table.get_data()
        control_group = self.data_table.get_control_group()
        
        if not data or not control_group:
            return
        
        ref_gene = self.data_table.get_ref_gene()
        results = Calculator.calculate_relative_expression(data, control_group, ref_gene)
        groups = self.data_table.groups.copy()
        
        settings = self.plot_settings.get_settings()
        self.plot_canvas.set_data(results, groups, settings)
    
    def on_plot_save_requested(self, fmt):
        """从设置面板保存图片"""
        self.plot_canvas.save_figure(fmt)
    
    def on_save_image(self):
        menu = QMenu(self)
        
        save_png = menu.addAction("保存为 PNG")
        save_pdf = menu.addAction("保存为 PDF")
        save_svg = menu.addAction("保存为 SVG")
        
        action = menu.exec(self.mapToGlobal(self.rect().center()))
        
        if action == save_png:
            self.plot_canvas.save_figure('png')
        elif action == save_pdf:
            self.plot_canvas.save_figure('pdf')
        elif action == save_svg:
            self.plot_canvas.save_figure('svg')
    
    def on_export_all(self):
        """导出输入数据和计算结果到同一个CSV"""
        file_path, _ = QFileDialog.getSaveFileName(
            self, "导出数据与结果", "qpcr_analysis.csv", "CSV 文件 (*.csv)"
        )
        if not file_path:
            return
        
        try:
            data = self.data_table.get_data()
            if not data:
                QMessageBox.warning(self, "警告", "没有数据可导出！")
                return
            
            groups = list(data.keys())
            genes = list(data[groups[0]].keys()) if groups else []
            
            # 获取计算结果
            control_group = self.data_table.get_control_group()
            ref_gene = self.data_table.get_ref_gene()
            results = {}
            if control_group:
                results = Calculator.calculate_relative_expression(data, control_group, ref_gene)
            
            with open(file_path, 'w', encoding='utf-8-sig') as f:
                # 第一部分：原始数据
                f.write("原始CT数据\n")
                header = ["基因-重复"] + groups
                f.write(",".join(header) + "\n")
                
                for gene in genes:
                    for rep in range(len(data[groups[0]][gene]) if groups and gene in data[groups[0]] else 0):
                        row_data = [f"{gene}-{rep+1}"]
                        for group in groups:
                            if gene in data[group] and rep < len(data[group][gene]):
                                row_data.append(str(data[group][gene][rep]))
                            else:
                                row_data.append("")
                        f.write(",".join(row_data) + "\n")
                
                # 空行分隔
                f.write("\n")
                
                # 第二部分：计算结果
                if results:
                    f.write("相对表达量计算结果 (2^-ΔΔCT)\n")
                    header = ["基因", "统计量"] + groups
                    f.write(",".join(header) + "\n")
                    
                    for gene_name, gene_data in results.items():
                        # 均值行
                        row_data = [gene_name, "均值"]
                        for group in groups:
                            if group in gene_data:
                                row_data.append(f"{gene_data[group]['mean']:.6f}")
                            else:
                                row_data.append("")
                        f.write(",".join(row_data) + "\n")
                        
                        # 标准差行
                        row_data = [gene_name, "标准差"]
                        for group in groups:
                            if group in gene_data:
                                row_data.append(f"{gene_data[group]['std']:.6f}")
                            else:
                                row_data.append("")
                        f.write(",".join(row_data) + "\n")
                        
                        # 显著性字母行
                        row_data = [gene_name, "显著性"]
                        for group in groups:
                            if group in gene_data:
                                row_data.append(gene_data[group].get('letters', ''))
                            else:
                                row_data.append("")
                        f.write(",".join(row_data) + "\n")
                
                # 添加对照组和内参基因信息
                f.write("\n")
                f.write(f"对照组,{control_group}\n")
                f.write(f"内参基因,{ref_gene}\n")
            
            QMessageBox.information(self, "成功", f"数据与结果已导出到:\n{file_path}")
        except Exception as e:
            QMessageBox.critical(self, "错误", f"导出失败:\n{str(e)}")
    
    def on_about(self):
        QMessageBox.about(self, "关于",
            "<b>Bodao--Make qPCR Great Again </b><br><br>"
            "版本: 1.2.0<br>"
            "统计方法: ANOVA + Tukey HSD<br><br>"
            "支持导出: PNG / PDF / SVG / CSV"
        )


def main():
    app = QApplication(sys.argv)
    app.setStyle('Fusion')
    
    font = app.font()
    font.setPointSize(10)
    app.setFont(font)
    
    # 应用扁平化样式表
    app.setStyleSheet("""
        /* 注意：不设置全局 QWidget 背景色，避免影响单元格编辑器 */
        
        QMainWindow {
            background-color: #eceff1;
        }
        
        QWidget {
            color: #263238;
            font-family: "Microsoft YaHei", "SimHei", sans-serif;
        }
        
        /* 标签 */
        QLabel {
            color: #37474f;
            padding: 2px;
        }
        
        /* 按钮 - 扁平化 */
        QPushButton {
            background-color: #546e7a;
            color: white;
            border: none;
            border-radius: 0px;
            padding: 6px 16px;
            font-weight: bold;
            min-height: 28px;
        }
        
        QPushButton:hover {
            background-color: #455a64;
        }
        
        QPushButton:pressed {
            background-color: #37474f;
        }
        
        /* 输入框 - 扁平化 */
        QLineEdit {
            background-color: white;
            border: 1px solid #b0bec5;
            border-radius: 0px;
            padding: 6px;
            color: #263238;
        }
        
        QLineEdit:focus {
            border: 2px solid #546e7a;
        }
        
        /* 下拉框 - 扁平化 */
        QComboBox {
            background-color: white;
            border: 1px solid #b0bec5;
            border-radius: 0px;
            padding: 6px;
            min-height: 28px;
            color: #263238;
        }
        
        QComboBox:hover {
            border: 1px solid #78909c;
        }
        
        QComboBox::drop-down {
            border: none;
            width: 24px;
            background-color: #cfd8dc;
        }
        
        QComboBox::drop-down:hover {
            background-color: #b0bec5;
        }
        
        QComboBox::down-arrow {
            image: none;
            border-left: 6px solid transparent;
            border-right: 6px solid transparent;
            border-top: 8px solid #37474f;
            width: 0px;
            height: 0px;
            background: transparent;
        }
        
        QComboBox QAbstractItemView {
            background-color: white;
            border: 1px solid #b0bec5;
            selection-background-color: #546e7a;
            selection-color: white;
            outline: none;
        }
        
        /* 数字输入框 - 扁平化 */
        QSpinBox {
            background-color: white;
            border: 1px solid #b0bec5;
            border-radius: 0px;
            padding: 6px;
            color: #263238;
        }
        
        QSpinBox:focus {
            border: 2px solid #546e7a;
        }
        
        QSpinBox::up-button {
            background-color: #cfd8dc;
            border: none;
            border-left: 1px solid #b0bec5;
            width: 20px;
        }
        
        QSpinBox::up-button:hover {
            background-color: #b0bec5;
        }
        
        QSpinBox::up-arrow {
            image: none;
            border-left: 5px solid transparent;
            border-right: 5px solid transparent;
            border-bottom: 7px solid #37474f;
            width: 0px;
            height: 0px;
            background: transparent;
        }
        
        QSpinBox::down-button {
            background-color: #cfd8dc;
            border: none;
            border-left: 1px solid #b0bec5;
            border-top: 1px solid #b0bec5;
            width: 20px;
        }
        
        QSpinBox::down-button:hover {
            background-color: #b0bec5;
        }
        
        QSpinBox::down-arrow {
            image: none;
            border-left: 5px solid transparent;
            border-right: 5px solid transparent;
            border-top: 7px solid #37474f;
            width: 0px;
            height: 0px;
            background: transparent;
        }
        
        /* 表格 - 扁平化 */
        QTableWidget {
            background-color: white;
            border: 1px solid #cfd8dc;
            border-radius: 0px;
            gridline-color: #eceff1;
            color: #263238;
        }
        
        QTableWidget::item {
            padding: 6px;
            border-bottom: 1px solid #eceff1;
        }
        
        QTableWidget::item:selected {
            background-color: #b0bec5;
            color: #263238;
        }
        
        /* 单元格编辑器 - 确保编辑时文字可见 */
        QTableWidget QLineEdit {
            background-color: white;
            color: #263238;
            border: 2px solid #546e7a;
            padding: 4px;
            selection-background-color: #546e7a;
            selection-color: white;
        }
        
        QHeaderView::section {
            background-color: #37474f;
            color: white;
            padding: 8px;
            border: none;
            font-weight: bold;
        }
        
        QHeaderView::section:hover {
            background-color: #263238;
        }
        
        /* 菜单栏 - 扁平化 */
        QMenuBar {
            background-color: #37474f;
            color: white;
            padding: 0px;
        }
        
        QMenuBar::item {
            background-color: transparent;
            padding: 8px 16px;
            border-radius: 0px;
        }
        
        QMenuBar::item:selected {
            background-color: #263238;
        }
        
        /* 菜单 - 扁平化 */
        QMenu {
            background-color: white;
            border: 1px solid #b0bec5;
            padding: 0px;
        }
        
        QMenu::item {
            padding: 8px 28px;
            border-radius: 0px;
            color: #263238;
        }
        
        QMenu::item:selected {
            background-color: #546e7a;
            color: white;
        }
        
        /* 滚动条 - 扁平化 */
        QScrollBar:vertical {
            background-color: #eceff1;
            width: 12px;
            border-radius: 0px;
        }
        
        QScrollBar::handle:vertical {
            background-color: #b0bec5;
            border-radius: 0px;
            min-height: 30px;
        }
        
        QScrollBar::handle:vertical:hover {
            background-color: #78909c;
        }
        
        QScrollBar:horizontal {
            background-color: #eceff1;
            height: 12px;
            border-radius: 0px;
        }
        
        QScrollBar::handle:horizontal {
            background-color: #b0bec5;
            border-radius: 0px;
            min-width: 30px;
        }
        
        QScrollBar::handle:horizontal:hover {
            background-color: #78909c;
        }
        
        /* 对话框 - 扁平化 */
        QDialog {
            background-color: #eceff1;
        }
        
        QMessageBox {
            background-color: #eceff1;
        }
        
        /* 分组框 - 扁平化 */
        QGroupBox {
            background-color: white;
            border: 1px solid #cfd8dc;
            border-radius: 0px;
            margin-top: 10px;
            padding-top: 10px;
            font-weight: bold;
            color: #263238;
        }
        
        QGroupBox::title {
            subcontrol-origin: margin;
            left: 10px;
            padding: 0 5px;
            color: #546e7a;
        }
        
        /* 分割线 QSplitter */
        QSplitter::handle {
            background-color: #b0bec5;
        }
        
        QSplitter::handle:horizontal {
            width: 4px;
        }
        
        QSplitter::handle:vertical {
            height: 4px;
        }
        
        QSplitter::handle:hover {
            background-color: #78909c;
        }
    """)
    
    window = MainWindow()
    window.show()
    
    sys.exit(app.exec())


if __name__ == '__main__':
    main()
