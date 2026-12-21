#!/usr/bin/env python3

#   Copyright (C) 2025   INAF - Osservatorio Astronomico di Cagliari
#
#   This program is free software: you can redistribute it and/or modify
#   it under the terms of the GNU General Public License as published by
#   the Free Software Foundation, either version 3 of the License, or
#   (at your option) any later version.
#
#   This program is distributed in the hope that it will be useful,
#   but WITHOUT ANY WARRANTY; without even the implied warranty of
#   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#   GNU General Public License for more details.
#
#   A copy of the GNU General Public License is distributed along with
#   this program in the COPYING file. If not, see: <https://www.gnu.org/licenses/>.

## @package model_builder
#  \ingroup python_tools
#  \brief Graphical tool to build models and write the input files.
#
#  The model builder opens and saves the YAML configurations of
#  `model_maker.py`, shows their settings in panels (particle, sphere types,
#  materials, radiation, geometry, hardware, files), checks them, builds the
#  model and writes the scatterer and geometry files, as `model_maker.py`
#  does. The model is built by the `nptm_model` module, and the settings are
#  described by `nptm_gui_config`. Beside the view of the model, a tab plots
#  the optical functions (`nptm_gui_materials`).
#
#  The tool requires python3, `numpy`, `yaml` and `PySide6`; the 3D export of
#  the model (`make_3D`) also requires `pyvista`. The view of the model
#  uses `pyvistaqt` (with `pyvista`) when it is installed, `matplotlib`
#  otherwise; the plots of the optical functions use `matplotlib`.
#
#  Usage: `model_builder.py [CONFIG] [--help] [--version]`.

import os
import random
import sys
import threading

## \cond
from nptm_version import __version__
## \endcond

import nptm_model
import nptm_gui_config as gc
import nptm_gui_materials as gmat
import nptm_gui_view as gv
from nptm_model import ModelError

## \cond
try:
    from PySide6 import QtCore, QtGui, QtWidgets
    HAVE_QT = True
except ImportError:
    HAVE_QT = False
_WindowBase = QtWidgets.QMainWindow if HAVE_QT else object
_WidgetBase = QtWidgets.QWidget if HAVE_QT else object
_DelegateBase = QtWidgets.QStyledItemDelegate if HAVE_QT else object
## \endcond

## \brief Background of the fields whose text is not valid.
INVALID_STYLE = "background-color: #f4c7c3;"

## \brief Colour of the table cells whose text is not valid.
INVALID_COLOUR = "#f4c7c3"

## \brief Colour of the table cells that the model does not use.
UNUSED_COLOUR = "#e0e0e0"

## \brief Delay between the last edit and the update of the view, in milliseconds.
UPDATE_DELAY = 600

## \brief Default lattice size above which the COMPACT generator asks first.
COMPACT_CONFIRM_ABOVE = 500

## \brief Table cells that show their selection with a border.
#
#  The selected cells keep their own background (the colour of a sphere
#  type, or the mark of a value that is not valid) and get a border in the
#  highlight colour of the palette. The class needs PySide6 (`HAVE_QT`).
class BorderSelectionDelegate(_DelegateBase):  # type: ignore[misc, valid-type]
    ## \brief Draw a cell.
    #
    #  \param painter: `QPainter` The painter.
    #  \param option: `QStyleOptionViewItem` The style of the cell.
    #  \param index: `QModelIndex` The cell.
    def paint(self, painter, option, index):
        selected_flag = QtWidgets.QStyle.StateFlag.State_Selected
        selected = bool(option.state & selected_flag)
        cell = QtWidgets.QStyleOptionViewItem(option)
        cell.state &= ~selected_flag
        super().paint(painter, cell, index)
        if selected:
            painter.save()
            pen = QtGui.QPen(option.palette.color(QtGui.QPalette.ColorRole.Highlight))
            pen.setWidth(2)
            painter.setPen(pen)
            painter.drawRect(option.rect.adjusted(1, 1, -1, -1))
            painter.restore()

## \brief Expandable list: a table with buttons to add, remove and move rows.
#
#  The editor does not change the model: it calls the functions given to
#  it, which change the model and refill the editor. The class needs PySide6
#  (`HAVE_QT`).
class ListEditor(_WidgetBase):  # type: ignore[misc, valid-type]
    ## \brief Create the editor.
    #
    #  \param columns: `list(str)` Titles of the columns.
    #  \param on_edit: `callable(editor, row)` Called when a cell of a row changes.
    #  \param on_add: `callable(editor, row)` Called by Add, with the selected
    #  row (-1 for none); None for a list of fixed length.
    #  \param on_remove: `callable(editor, row)` Called by Remove, with the
    #  selected row (optional).
    #  \param on_move: `callable(editor, row, step)` Called by Up (-1) and
    #  Down (+1), with the selected row (optional).
    #  \param browse: `tuple(str, callable(editor))` Text and function of one
    #  more button (optional).
    #  \param on_select: `callable(editor, row)` Called when the selected row
    #  changes (optional).
    #  \param on_header: `callable(editor, column)` Called when the header
    #  of a column is clicked (optional).
    def __init__(self, columns, on_edit, on_add=None, on_remove=None, on_move=None, browse=None, on_select=None,
                 on_header=None):
        super().__init__()
        ## \brief Whether the table is being filled.
        self.loading = False
        ## \brief Function called when a cell changes.
        self.on_edit = on_edit
        ## \brief Function called when the selected row changes.
        self.on_select = on_select
        ## \brief The table.
        self.table = QtWidgets.QTableWidget(0, len(columns))
        self.table.setItemDelegate(BorderSelectionDelegate(self.table))
        self.table.setHorizontalHeaderLabels(list(columns))
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.cellChanged.connect(lambda row, column: self.cell_changed(row))
        self.table.currentCellChanged.connect(lambda row, column, old_row, old_column: self.row_selected(row))
        if on_header is not None:
            self.table.horizontalHeader().setSectionsClickable(True)
            self.table.horizontalHeader().sectionClicked.connect(lambda column: on_header(self, column))
        layout = QtWidgets.QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.table)
        buttons = []
        if on_add is not None:
            buttons.append(("Add", lambda: on_add(self, self.table.currentRow())))
        if on_remove is not None:
            buttons.append(("Remove", lambda: on_remove(self, self.table.currentRow())))
        if on_move is not None:
            buttons.append(("Up", lambda: on_move(self, self.table.currentRow(), -1)))
            buttons.append(("Down", lambda: on_move(self, self.table.currentRow(), 1)))
        if browse is not None:
            buttons.append((browse[0], lambda: browse[1](self)))
        ## \brief The buttons under the table, by their first text.
        self.buttons = {}
        if buttons:
            row = QtWidgets.QHBoxLayout()
            for text, slot in buttons:
                button = QtWidgets.QPushButton(text)
                button.clicked.connect(lambda checked=False, s=slot: s())
                row.addWidget(button)
                self.buttons[text] = button
            row.addStretch(1)
            layout.addLayout(row)

    ## \brief Texts of the cells.
    #
    #  \return rows: `list(list(str))` The texts, by row and column.
    def rows(self):
        result = []
        for i in range(self.table.rowCount()):
            texts = []
            for j in range(self.table.columnCount()):
                item = self.table.item(i, j)
                texts.append(item.text() if item is not None else "")
            result.append(texts)
        return result

    ## \brief Fill the table.
    #
    #  \param rows: `list(list(str))` The texts, by row and column.
    #  \param labels: `list(str)` Labels of the rows (optional: numbers).
    #  \param locked: `set(int)` Columns that cannot be edited (optional).
    #  \param columns: `list(str)` New titles of the columns (optional).
    def set_rows(self, rows, labels=None, locked=(), columns=None):
        self.loading = True
        try:
            current = self.table.currentRow()
            if columns is not None:
                self.table.setColumnCount(len(columns))
                self.table.setHorizontalHeaderLabels(list(columns))
            self.table.setRowCount(len(rows))
            if labels is not None:
                self.table.setVerticalHeaderLabels(list(labels))
            for i, texts in enumerate(rows):
                for j in range(self.table.columnCount()):
                    item = QtWidgets.QTableWidgetItem(texts[j] if j < len(texts) else "")
                    if j in locked:
                        item.setFlags(item.flags() & ~QtCore.Qt.ItemFlag.ItemIsEditable)
                        item.setBackground(QtGui.QBrush(QtGui.QColor(UNUSED_COLOUR)))
                    self.table.setItem(i, j, item)
            if rows:
                self.table.setCurrentCell(min(max(current, 0), len(rows) - 1), 0)
            self.table.resizeColumnsToContents()
            self.table.horizontalHeader().setStretchLastSection(True)
        finally:
            self.loading = False

    ## \brief Change the texts of some columns and the row labels in place.
    #
    #  Unlike `set_rows()`, the items are kept, so that an edit in progress
    #  in another column is not lost. The number of rows must not change.
    #
    #  \param rows: `list(list(str))` The texts, by row and column.
    #  \param columns: `set(int)` The columns to change.
    #  \param labels: `list(str)` Labels of the rows (optional).
    def update_texts(self, rows, columns, labels=None):
        was_loading = self.loading
        self.loading = True
        try:
            for i, texts in enumerate(rows):
                for j in columns:
                    item = self.table.item(i, j)
                    if item is not None and item.text() != texts[j]:
                        item.setText(texts[j])
            if labels is not None:
                self.table.setVerticalHeaderLabels(list(labels))
            self.table.resizeColumnsToContents()
            self.table.horizontalHeader().setStretchLastSection(True)
        finally:
            self.loading = was_loading

    ## \brief Select a row.
    #
    #  \param row: `int` The row.
    def select(self, row):
        if 0 <= row < self.table.rowCount():
            self.table.setCurrentCell(row, 0)

    ## \brief Mark a row as valid or not.
    #
    #  \param row: `int` The row.
    #  \param invalid: `bool` Whether the row is not valid.
    def mark(self, row, invalid):
        was_loading = self.loading
        self.loading = True
        try:
            for j in range(self.table.columnCount()):
                item = self.table.item(row, j)
                if item is not None and (item.flags() & QtCore.Qt.ItemFlag.ItemIsEditable):
                    item.setBackground(QtGui.QBrush(QtGui.QColor(INVALID_COLOUR)) if invalid else QtGui.QBrush())
        finally:
            self.loading = was_loading

    ## \brief Handle the change of a cell.
    #
    #  \param row: `int` The row of the cell.
    def cell_changed(self, row):
        if not self.loading:
            self.on_edit(self, row)

    ## \brief Handle the change of the selected row.
    #
    #  \param row: `int` The new row.
    def row_selected(self, row):
        if not self.loading and self.on_select is not None:
            self.on_select(self, row)

## \brief Three numbers, or none: the sizes of a box.
#
#  The class needs PySide6 (`HAVE_QT`).
class BoxEditor(_WidgetBase):  # type: ignore[misc, valid-type]
    ## \brief Create the editor.
    #
    #  \param on_edit: `callable()` Called when a value is edited.
    def __init__(self, on_edit):
        super().__init__()
        layout = QtWidgets.QHBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        ## \brief The fields of the x, y and z sizes.
        self.edits = []
        for axis in ("x", "y", "z"):
            layout.addWidget(QtWidgets.QLabel(axis))
            edit = QtWidgets.QLineEdit()
            edit.setPlaceholderText("none")
            edit.editingFinished.connect(lambda: on_edit())
            layout.addWidget(edit)
            self.edits.append(edit)

    ## \brief Texts of the three fields.
    #
    #  \return texts: `list(str)` The texts.
    def texts(self):
        return [edit.text() for edit in self.edits]

    ## \brief Fill the three fields.
    #
    #  \param texts: `list(str)` Three texts, or none to clear them.
    def set_texts(self, texts):
        for i, edit in enumerate(self.edits):
            edit.setText(texts[i] if i < len(texts) else "")

## \brief View of the model: 3D drawing, requirements and update controls.
#
#  The drawing uses `pyvistaqt` when it is installed, `matplotlib`
#  otherwise, and a message when neither is. The class needs PySide6
#  (`HAVE_QT`).
class ModelPanel(_WidgetBase):  # type: ignore[misc, valid-type]
    ## \brief Create the panel.
    #
    #  \param on_update: `callable()` Called by the Update button.
    #  \param backend: `str` The library chosen by the user (optional: the
    #  first installed one).
    #  \param on_type: `callable(int)` Called when the type selected in the
    #  table changes, with the type (None when no type row is selected)
    #  (optional).
    #  \param background: `str` Colour of the background, as `#rrggbb`
    #  (optional: the default of the library).
    def __init__(self, on_update, backend=None, on_type=None, background=None):
        super().__init__()
        ## \brief Colour of the background, as `#rrggbb` (None for the default of the library).
        self.background = background if gv.is_colour(background) else None
        ## \brief Function called when the selected type changes.
        self.on_type = on_type
        ## \brief Type of each row of the table (None for the other rows).
        self.row_types = []
        ## \brief The type selected in the table (None for none).
        self.selected_type = None
        ## \brief Whether the table is being filled.
        self.filling = False
        ## \brief Layout of the panel.
        self.panel_layout = QtWidgets.QVBoxLayout(self)
        ## \brief Library of the drawing (`pyvista`, `matplotlib` or None).
        self.backend = None
        ## \brief The pyvistaqt plotter (None with the other libraries).
        self.plotter = None
        ## \brief The matplotlib canvas (None with the other libraries).
        self.canvas = None
        ## \brief The matplotlib 3D axes (None with the other libraries).
        self.axes = None
        ## \brief The widget of the drawing.
        self.drawing = None
        ## \brief Whether the next drawing keeps the camera (false after a new model).
        self.keep_view = False
        ## \brief The scene drawn (None before the first model).
        self.scene = None
        self.set_backend(backend)
        layout = self.panel_layout
        row = QtWidgets.QHBoxLayout()
        ## \brief Switch of the automatic updates.
        self.auto = QtWidgets.QCheckBox("Update automatically")
        self.auto.setChecked(True)
        self.auto.setToolTip("Build the model again after each change (random models too).")
        row.addWidget(self.auto)
        button = QtWidgets.QPushButton("Update")
        button.clicked.connect(lambda checked=False: on_update())
        row.addWidget(button)
        row.addStretch(1)
        ## \brief Switch of the axes through the origin.
        self.origin = QtWidgets.QCheckBox("Origin axes")
        self.origin.setChecked(True)
        self.origin.setToolTip("Draw the x, y and z axes through the origin of the coordinates.")
        self.origin.toggled.connect(lambda checked: self.redraw())
        row.addWidget(self.origin)
        ## \brief Switch of the see-through spheres.
        self.see_through = QtWidgets.QCheckBox("See-through spheres")
        self.see_through.setToolTip("Draw the spheres translucent, to see the origin and the inner spheres.")
        self.see_through.toggled.connect(lambda checked: self.redraw())
        row.addWidget(self.see_through)
        layout.addLayout(row)
        limits_row = QtWidgets.QHBoxLayout()
        ## \brief Switch of the sphere of the maximum radius.
        self.max_radius = QtWidgets.QCheckBox("Maximum radius")
        self.max_radius.setChecked(True)
        self.max_radius.setToolTip("Draw the maximum radius of a random particle as a transparent sphere "
                                   "(shown only for a random particle with a maximum radius).")
        self.max_radius.toggled.connect(lambda checked: self.redraw())
        limits_row.addWidget(self.max_radius)
        ## \brief Switch of the edges of the bounding box.
        self.bounding_box = QtWidgets.QCheckBox("Bounding box")
        self.bounding_box.setChecked(True)
        self.bounding_box.setToolTip("Draw the edges of the bounding box of the random generators (shown only "
                                     "for a random particle with a bounding box).")
        self.bounding_box.toggled.connect(lambda checked: self.redraw())
        limits_row.addWidget(self.bounding_box)
        limits_row.addStretch(1)
        layout.addLayout(limits_row)
        view_row = QtWidgets.QHBoxLayout()
        view_row.addWidget(QtWidgets.QLabel("View:"))
        ## \brief Buttons of the orientations of the view, by direction (None: reset).
        self.view_buttons = {}
        for direction, text, tip in (
                (None, "Reset", "Reset the orientation and the zoom to show the whole particle."),
                ('x', "Along x", "Look along the x axis, from its positive side (z upwards)."),
                ('y', "Along y", "Look along the y axis, from its positive side (z upwards)."),
                ('z', "Along z", "Look along the z axis, from its positive side (y upwards).")):
            view_button = QtWidgets.QPushButton(text)
            view_button.setToolTip(tip)
            view_button.clicked.connect(lambda checked=False, d=direction: self.orient(d))
            view_row.addWidget(view_button)
            self.view_buttons[direction] = view_button
        view_row.addStretch(1)
        layout.addLayout(view_row)
        self.show_limit_switches(None)
        ## \brief State of the view (up to date, updating, problems).
        self.status = QtWidgets.QLabel("")
        self.status.setWordWrap(True)
        layout.addWidget(self.status)
        ## \brief Table of the types and of the requirements.
        self.table = QtWidgets.QTableWidget(0, 2)
        self.table.setItemDelegate(BorderSelectionDelegate(self.table))
        self.table.setHorizontalHeaderLabels(["Quantity", "Value"])
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.verticalHeader().setVisible(False)
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionMode(QtWidgets.QAbstractItemView.SelectionMode.SingleSelection)
        self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setToolTip("Select a type to give it to the spheres added on the Spheres page.")
        self.table.currentCellChanged.connect(lambda row, column, old_row, old_column: self.row_chosen(row))
        layout.addWidget(self.table, 2)
        ## \brief Rows shown in the table: (label, value, level, colour).
        self.rows = []

    ## \brief Handle the selection of a row of the table.
    #
    #  \param row: `int` The selected row (-1 for none).
    def row_chosen(self, row):
        if self.filling:
            return
        self.set_selected_type(self.row_types[row] if 0 <= row < len(self.row_types) else None)

    ## \brief Change the selected type and tell the window.
    #
    #  \param sphere_type: `int` The type (None for none).
    def set_selected_type(self, sphere_type):
        if sphere_type == self.selected_type:
            return
        self.selected_type = sphere_type
        if self.on_type is not None:
            self.on_type(sphere_type)

    ## \brief Draw with another library.
    #
    #  The drawing widget is replaced; the scene shown, if any, is drawn
    #  again with the new library.
    #
    #  \param preferred: `str` `pyvista` or `matplotlib` (None: the first
    #  installed one).
    #  \return backend: `str` The library in use (None if none could start).
    def set_backend(self, preferred):
        if self.drawing is not None:
            if self.plotter is not None:
                self.plotter.close()
            self.panel_layout.removeWidget(self.drawing)
            self.drawing.setParent(None)
            self.drawing.deleteLater()
        self.plotter = None
        self.canvas = None
        self.axes = None
        self.backend = gv.view_backend(preferred)
        drawing = None
        if self.backend == "pyvista":
            try:
                from pyvistaqt import QtInteractor
                self.plotter = QtInteractor(self)
                # The orientation widget, once: the drawings keep the camera
                # that it follows.
                self.plotter.add_axes()
                drawing = self.plotter.interactor
            except Exception as ex:
                self.backend = None
                self.plotter = None
                drawing = QtWidgets.QLabel("The pyvista view could not start (%s)."%str(ex))
        elif self.backend == "matplotlib":
            try:
                from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
                from matplotlib.figure import Figure
                figure = Figure(figsize=(5, 5))
                self.canvas = FigureCanvasQTAgg(figure)
                self.axes = figure.add_subplot(111, projection='3d')
                drawing = self.canvas
            except Exception as ex:
                self.backend = None
                self.canvas = None
                self.axes = None
                drawing = QtWidgets.QLabel("The matplotlib view could not start (%s)."%str(ex))
        else:
            drawing = QtWidgets.QLabel("Install pyvistaqt (or matplotlib) to see the model.")
        if isinstance(drawing, QtWidgets.QLabel):
            drawing.setWordWrap(True)
        self.drawing = drawing
        self.panel_layout.insertWidget(0, drawing, 3)
        self.keep_view = False
        if self.scene is not None:
            self.draw(self.scene)
        else:
            self.apply_background()
        return self.backend

    ## \brief Show the background colour in the drawing, also without a model.
    def apply_background(self):
        if self.plotter is not None:
            gv.background_pyvista(self.plotter, self.background)
            self.plotter.render()
        elif self.axes is not None:
            gv.background_matplotlib(self.axes, self.background)
            if self.canvas is not None:
                self.canvas.draw_idle()

    ## \brief Change the background colour of the view.
    #
    #  \param colour: `str` The colour, as `#rrggbb` (None for the default of the library).
    def set_background(self, colour):
        self.background = colour if gv.is_colour(colour) else None
        if self.scene is not None:
            self.redraw()
        else:
            self.apply_background()

    ## \brief Clear the view and the table (no model).
    def clear(self):
        self.scene = None
        self.rows = []
        self.row_types = []
        self.filling = True
        try:
            self.table.setRowCount(0)
        finally:
            self.filling = False
        self.set_selected_type(None)
        self.set_status("")
        self.show_limit_switches(None)
        self.keep_view = False
        if self.plotter is not None:
            gv.clear_pyvista(self.plotter)
            self.plotter.render()
        elif self.axes is not None:
            self.axes.clear()
            gv.background_matplotlib(self.axes, self.background)
            if self.canvas is not None:
                self.canvas.draw_idle()

    ## \brief Show the state of the view.
    #
    #  \param text: `str` The text.
    #  \param level: `str` INFO, WARNING or ERROR.
    def set_status(self, text, level="INFO"):
        colours = {"WARNING": "#a05a00", "ERROR": "#b00020"}
        self.status.setStyleSheet("color: %s;"%colours[level] if level in colours else "")
        self.status.setText(text)

    ## \brief Show the switches of the limits that the particle has.
    #
    #  The maximum radius and the bounding box are limits of the random
    #  generators: their switches are shown only for a random particle that
    #  has them.
    #
    #  \param scn: `dict` The scene, as returned by `nptm_gui_view.scene()`
    #  (None: no model).
    def show_limit_switches(self, scn):
        self.max_radius.setVisible(bool(scn and scn.get('max_rad')))
        self.bounding_box.setVisible(bool(scn and scn.get('bbox')))

    ## \brief Show a built model.
    #
    #  The table lists the types (with the defined types that no sphere
    #  uses, which the build leaves out), then the requirements; the
    #  selected type stays selected.
    #
    #  \param result: `dict` The result of `nptm_gui_view.build_view()`.
    #  \param defined: `list(dict)` The types of the configuration, as
    #  returned by `nptm_gui_config.type_rows()` (optional: only the types
    #  of the build).
    def show_model(self, result, defined=None):
        scn = result['scene']
        self.show_limit_switches(scn)
        types = {t['type']: t for t in scn['types']}
        for i, row in enumerate(defined or []):
            if (i + 1) not in types:
                types[i + 1] = {'type': i + 1, 'radius': row['radius'], 'layers': row['layers'], 'count': 0,
                                'colour': gv.type_colour(i + 1)}
        rows = []
        self.row_types = []
        for type_id in sorted(types):
            sphere_type = types[type_id]
            rows.append(("Type %d"%sphere_type['type'],
                         "r = %.4e m, %d layer%s, %d sphere%s"%(
                             sphere_type['radius'], sphere_type['layers'], "" if sphere_type['layers'] == 1 else "s",
                             sphere_type['count'], "" if sphere_type['count'] == 1 else "s"),
                         "INFO", sphere_type['colour']))
            self.row_types.append(type_id)
        rows += [(label, value, level, None) for label, value, level in result['rows']]
        self.row_types += [None] * len(result['rows'])
        self.rows = rows
        self.filling = True
        self.table.setRowCount(len(rows))
        for i, (label, value, level, colour) in enumerate(rows):
            label_item = QtWidgets.QTableWidgetItem(label)
            if colour is not None:
                label_item.setBackground(QtGui.QBrush(QtGui.QColor(colour)))
                label_item.setForeground(QtGui.QBrush(QtGui.QColor("#ffffff")))
            value_item = QtWidgets.QTableWidgetItem(value)
            if level in ("WARNING", "ERROR"):
                value_item.setForeground(QtGui.QBrush(QtGui.QColor("#b00020")))
            self.table.setItem(i, 0, label_item)
            self.table.setItem(i, 1, value_item)
        # The rows that are not types have None in row_types: a selected
        # type of None must not select the first of them.
        self.table.clearSelection()
        if self.selected_type is not None and self.selected_type in self.row_types:
            self.table.setCurrentCell(self.row_types.index(self.selected_type), 0)
        else:
            self.table.setCurrentCell(-1, -1)
            self.table.clearSelection()
        self.filling = False
        if self.selected_type is not None and self.selected_type not in self.row_types:
            self.set_selected_type(None)
        self.table.resizeColumnsToContents()
        self.table.horizontalHeader().setStretchLastSection(True)
        self.draw(scn)

    ## \brief Drawing options chosen in the panel.
    #
    #  \return options: `dict` The options of `nptm_gui_view.draw_matplotlib()`.
    def options(self):
        return {
            'origin': self.origin.isChecked(), 'see_through': self.see_through.isChecked(),
            'max_radius': self.max_radius.isChecked(), 'bounding_box': self.bounding_box.isChecked(),
            'background': self.background
        }

    ## \brief Draw a scene with the available library.
    #
    #  \param scn: `dict` The scene, as returned by `nptm_gui_view.scene()`.
    #
    #  The camera (orientation and zoom) is kept, also when the particle
    #  grows, except for the first drawing of a model, after a change of
    #  library and with the view buttons.
    def draw(self, scn):
        self.scene = scn
        if self.plotter is not None:
            gv.draw_pyvista(self.plotter, scn, self.options(), keep_view=self.keep_view)
        elif self.axes is not None:
            gv.draw_matplotlib(self.axes, scn, self.options(), keep_view=self.keep_view)
            if self.canvas is not None:
                self.canvas.draw_idle()
        self.keep_view = True

    ## \brief Turn the view along an axis, or back to the default orientation.
    #
    #  The zoom frames the whole particle.
    #
    #  \param direction: `str` `x`, `y`, `z`, or None for the default orientation.
    def orient(self, direction):
        if self.scene is None:
            return
        self.keep_view = False
        self.draw(self.scene)
        if self.plotter is not None:
            gv.orient_pyvista(self.plotter, direction)
        elif self.axes is not None:
            gv.orient_matplotlib(self.axes, direction)
            if self.canvas is not None:
                self.canvas.draw_idle()

    ## \brief Library that draws the view, for the export.
    #
    #  \return backend: `str` `pyvista`, `matplotlib`, or None if no library draws the view.
    def drawing_backend(self):
        if self.plotter is not None:
            return "pyvista"
        return "matplotlib" if self.axes is not None else None

    ## \brief Whether the view shows a model that can be exported.
    #
    #  \return ready: `bool` True if a library draws the view and a model is shown.
    def can_export(self):
        return self.scene is not None and self.drawing_backend() is not None

    ## \brief Save the view as an image (see `nptm_gui_view.export_view()`).
    #
    #  \param path: `str` The file, with the extension of one of the formats of the library.
    def export(self, path):
        if self.plotter is not None:
            gv.export_view("pyvista", self.plotter, path)
        else:
            gv.export_view("matplotlib", self.axes.figure, path)

    ## \brief Draw the last scene again (after a change of the options).
    def redraw(self):
        if self.scene is not None:
            self.draw(self.scene)

    ## \brief Release the drawing library (when the window closes).
    def close_view(self):
        if self.plotter is not None:
            self.plotter.close()

## \brief Panel of the optical functions: plots of the files and table of the materials.
#
#  With tabulated optical functions (`diel_flag` 0) the panel plots the file chosen
#  in its list, with the range of the calculation and the values that the
#  last build uses at its scales, and shows what the file contains, which
#  materials use it and its problems; with one constant per material
#  (`diel_flag` -1) it lists the dielectric constants and their refractive indices.
#  The class needs PySide6 (`HAVE_QT`).
class MaterialsPanel(_WidgetBase):  # type: ignore[misc, valid-type]
    ## \brief Create the panel.
    #
    #  \param on_change: `callable()` Called after the panel shows another
    #  file or model (optional).
    def __init__(self, on_change=None):
        super().__init__()
        ## \brief Function called after the panel shows another file or model.
        self.on_change = on_change
        layout = QtWidgets.QVBoxLayout(self)
        row = QtWidgets.QHBoxLayout()
        ## \brief Label of the list of the files.
        self.file_label = QtWidgets.QLabel("File")
        row.addWidget(self.file_label)
        ## \brief List of the files of optical functions.
        self.file_choice = QtWidgets.QComboBox()
        self.file_choice.setToolTip("File of optical functions to plot (the files of the Materials page).")
        self.file_choice.currentIndexChanged.connect(lambda index: self.choice_changed())
        row.addWidget(self.file_choice, 1)
        ## \brief Quantity plotted.
        self.quantity = QtWidgets.QComboBox()
        self.quantity.addItems([text for key, text in gmat.QUANTITIES])
        self.quantity.setToolTip("Plot the dielectric function or the refractive index (n + ik, its square root).")
        self.quantity.currentIndexChanged.connect(lambda index: self.redraw())
        row.addWidget(self.quantity)
        layout.addLayout(row)
        options = QtWidgets.QHBoxLayout()
        ## \brief Switch of the whole table (otherwise the range of the calculation).
        self.whole = QtWidgets.QCheckBox("Whole file")
        self.whole.setToolTip("Show all the tabulated wavelengths, not only the range of the calculation.")
        self.whole.toggled.connect(lambda checked: self.redraw())
        options.addWidget(self.whole)
        ## \brief Switch of the logarithmic wavelength axis.
        self.log_scale = QtWidgets.QCheckBox("Logarithmic wavelengths")
        self.log_scale.toggled.connect(lambda checked: self.redraw())
        options.addWidget(self.log_scale)
        options.addStretch(1)
        layout.addLayout(options)
        ## \brief The matplotlib figure (None without matplotlib).
        self.figure = None
        ## \brief The matplotlib canvas (None without matplotlib).
        self.canvas = None
        try:
            from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
            from matplotlib.figure import Figure
            self.figure = Figure(figsize=(5, 4))
            self.canvas = FigureCanvasQTAgg(self.figure)
            drawing = self.canvas
        except Exception as ex:
            drawing = QtWidgets.QLabel("Install matplotlib to plot the optical functions (%s)."%str(ex))
            drawing.setWordWrap(True)
        layout.addWidget(drawing, 3)
        ## \brief Table of the file or of the materials.
        self.table = QtWidgets.QTableWidget(0, 2)
        self.table.setItemDelegate(BorderSelectionDelegate(self.table))
        self.table.setHorizontalHeaderLabels(["Quantity", "Value"])
        self.table.horizontalHeader().setStretchLastSection(True)
        self.table.verticalHeader().setVisible(False)
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setWordWrap(True)
        layout.addWidget(self.table, 2)
        ## \brief The model shown (None before the first one).
        self.model = None
        ## \brief Folder of the YAML file of the model.
        self.base = "."
        ## \brief Scatterer configuration of the last build (None if none).
        self.sconf = None
        ## \brief The files of the model, as returned by `nptm_gui_materials.file_entries()`.
        self.entries = []
        ## \brief Rows shown in the table: (label, value, level).
        self.rows = []
        ## \brief Index (from 1) of the file plotted, 0 for none.
        self.current = 0
        ## \brief Whether the list of the files is being filled.
        self.filling = False

    ## \brief Show the optical functions of a model.
    #
    #  \param model: `dict` The model configuration.
    #  \param base: `str` Folder of the YAML file (the paths are relative to it).
    #  \param sconf: `dict` The scatterer configuration of the last build of
    #  this model, or None if it is out of date or failed.
    def show_model(self, model, base, sconf):
        self.model = model
        self.base = base
        self.sconf = sconf
        files = gc.uses_files(model)
        self.entries = gmat.file_entries(model, base) if files else []
        self.filling = True
        try:
            self.file_choice.clear()
            self.file_choice.addItems(["%d: %s"%(e['index'], e['name']) for e in self.entries])
            if self.entries:
                if not 1 <= self.current <= len(self.entries):
                    used = [e['index'] for e in self.entries if e['uses']]
                    self.current = used[0] if used else 1
                self.file_choice.setCurrentIndex(self.current - 1)
            else:
                self.current = 0
        finally:
            self.filling = False
        for widget in (self.file_label, self.file_choice, self.whole, self.log_scale):
            widget.setEnabled(files)
        self.quantity.setEnabled(files)
        self.redraw()

    ## \brief Plot a file (from the Materials page).
    #
    #  \param index: `int` Index of the file, from 1.
    def select_file(self, index):
        if 1 <= index <= len(self.entries) and index != self.current:
            self.file_choice.setCurrentIndex(index - 1)

    ## \brief Plot the file chosen in the list.
    def choice_changed(self):
        if self.filling:
            return
        self.current = self.file_choice.currentIndex() + 1
        self.redraw()

    ## \brief Clear the plot and the table (no model).
    def clear(self):
        self.model = None
        self.sconf = None
        self.entries = []
        self.current = 0
        self.filling = True
        try:
            self.file_choice.clear()
        finally:
            self.filling = False
        self.set_rows([])
        if self.figure is not None:
            self.figure.clear()
            self.canvas.draw_idle()
        if self.on_change is not None:
            self.on_change()

    ## \brief The file shown.
    #
    #  \return entry: `dict` The file, as returned by
    #  `nptm_gui_materials.file_entries()`, or None if there is none.
    def current_entry(self):
        if self.model is None or not gc.uses_files(self.model) or not 1 <= self.current <= len(self.entries):
            return None
        return self.entries[self.current - 1]

    ## \brief Fill the table.
    #
    #  \param rows: `list(tuple(str, str, str))` (label, value, level) for each row.
    def set_rows(self, rows):
        self.rows = rows
        self.table.setRowCount(len(rows))
        for i, (label, value, level) in enumerate(rows):
            value_item = QtWidgets.QTableWidgetItem(value)
            value_item.setToolTip(value)
            if level in ("WARNING", "ERROR"):
                value_item.setForeground(QtGui.QBrush(QtGui.QColor("#b00020")))
            self.table.setItem(i, 0, QtWidgets.QTableWidgetItem(label))
            self.table.setItem(i, 1, value_item)
        self.table.resizeColumnToContents(0)
        self.table.resizeRowsToContents()

    ## \brief Draw the plot and fill the table again (after a change of the options).
    def redraw(self):
        if self.model is None:
            return
        rows = []
        table = None
        used = None
        message = None
        if not gc.uses_files(self.model):
            rows = gmat.constant_rows(self.model)
            message = ("One dielectric constant per material (optical functions -1): the table lists them. "
                       "Choose tabulated optical functions (0) on the Materials page to plot files.")
        elif not self.entries:
            message = "No files of optical functions: add them on the Materials page."
        else:
            entry = self.entries[self.current - 1]
            table = gmat.cached_table(entry['path'])
            used = gmat.used_values(self.sconf, entry['index'])
            rows = gmat.file_rows(entry, table, self.model, used)
            if len(table.wavelengths) < 2:
                message = "%s: nothing to plot (see the table)."%entry['name']
        rows.append(gmat.medium_row(self.model))
        self.set_rows(rows)
        if self.figure is not None:
            options = {
                'quantity': gmat.QUANTITIES[max(self.quantity.currentIndex(), 0)][0],
                'whole': self.whole.isChecked(), 'log': self.log_scale.isChecked(),
                'span': gmat.wavelength_range(self.model), 'message': message
            }
            try:
                gmat.draw_table(self.figure, table, used, options)
            except Exception as ex:
                gmat.draw_table(self.figure, None, None, {'message': "The plot failed: %s"%str(ex)})
            self.canvas.draw_idle()
        if self.on_change is not None:
            self.on_change()

## \brief Main window of the model builder.
#
#  The class needs PySide6 (`HAVE_QT`).
class MainWindow(_WindowBase):  # type: ignore[misc, valid-type]
    ## \brief Create the window, with a new model or the one of a file.
    #
    #  \param path: `str` YAML configuration to open (None for a new model).
    def __init__(self, path=None):
        super().__init__()
        ## \brief The model configuration shown by the window.
        self.model = gc.new_config()
        ## \brief Path of the YAML configuration (None for a new model).
        self.path = None
        ## \brief Whether the configuration has unsaved changes.
        self.dirty = False
        ## \brief Widgets of the settings, by (section, key).
        self.widgets = {}
        ## \brief Settings, by (section, key).
        self.fields = {}
        ## \brief Settings whose text is not valid: message by (section, key).
        self.invalid = {}
        ## \brief Table rows whose text is not valid: message by (table, row).
        self.invalid_rows = {}
        ## \brief Containers of the folder fields, by (section, key).
        self.containers = {}
        ## \brief Index of the sphere type whose layers are shown.
        self.current_type = 0
        ## \brief Whether the fields are being filled from the model.
        self.loading = False
        ## \brief Message log.
        self.log_view = QtWidgets.QPlainTextEdit()
        self.log_view.setReadOnly(True)
        self.log_view.setMaximumBlockCount(5000)
        ## \brief Table of the sphere types.
        self.types_editor = ListEditor(
            [title + (" (%s)"%unit if unit else "") for title, unit in gc.type_columns()],
            lambda editor, row: self.type_edited(row),
            on_add=lambda editor, row: self.type_add(row),
            on_remove=lambda editor, row: self.type_remove(row),
            on_select=lambda editor, row: self.type_selected(row))
        ## \brief Title of the layer tables.
        self.layers_title = QtWidgets.QLabel("Layers")
        ## \brief Table of the layer radii of the selected type.
        self.radii_editor = ListEditor(["Fraction of the radius"], lambda editor, row: self.radius_edited(row))
        ## \brief Table of the materials of the selected type.
        self.materials_editor = ListEditor(
            list(gc.material_columns(False)), lambda editor, row: self.material_edited(row))
        ## \brief Switch of the random positions.
        self.random_positions = QtWidgets.QCheckBox("Random positions")
        ## \brief Switch of the random types.
        self.random_types = QtWidgets.QCheckBox("Random types")
        ## \brief Number of spheres.
        self.spheres_count = QtWidgets.QLabel("")
        ## \brief Button that draws a new random particle (a new seed).
        self.new_particle = QtWidgets.QPushButton("New random particle")
        self.new_particle.setToolTip("Choose a new random seed and build the particle again.")
        ## \brief Spheres of the last build (None if it is not shown).
        self.generated = None
        ## \brief Numbers of the spheres that overlap in the last build.
        self.overlapping = set()
        ## \brief Numbers of the spheres of an inclusion outside its coating in the last build.
        self.protruding = set()
        ## \brief Whether the particle of the last Build can be computed (no overlaps, no spheres outside the coating).
        self.geometry_ok = False
        ## \brief Table of the spheres.
        self.spheres_editor = ListEditor(
            [title + (" (%s)"%unit if unit else "") for title, unit in gc.sphere_columns()],
            lambda editor, row: self.sphere_edited(row),
            on_add=lambda editor, row: self.sphere_add(row),
            on_remove=lambda editor, row: self.sphere_remove(row),
            on_move=lambda editor, row, step: self.sphere_move(row, step),
            on_header=lambda editor, column: self.spheres_sort(column))
        ## \brief Button that removes all the spheres.
        self.remove_all = QtWidgets.QPushButton("Remove all")
        self.remove_all.setToolTip("Remove all the spheres (Add places the first one at the origin).")
        ## \brief Last sort of the spheres table: (column, descending), or None.
        self.spheres_order = None
        ## \brief Answers to the question about large COMPACT lattices, by (radius, maximum radius).
        self.compact_answers = {}
        ## \brief Saved preferences of the user (the library of the view).
        self.settings = QtCore.QSettings("NP_TMcode", "model_builder")
        ## \brief View of the model and of its requirements.
        self.view_panel = ModelPanel(lambda: self.start_update(force=True), self.saved_backend(),
                                     lambda sphere_type: self.update_add_caption(), self.saved_background())
        ## \brief Plots of the optical functions.
        self.materials_panel = MaterialsPanel(lambda: self.fill_preview())
        ## \brief Text above the preview of the file of optical functions.
        self.preview_label = QtWidgets.QLabel("")
        self.preview_label.setWordWrap(True)
        ## \brief Preview of the file of optical functions chosen.
        self.preview = QtWidgets.QTableWidget(0, 3)
        self.preview.setHorizontalHeaderLabels(["Wavelength (m)", "Re(\u03b5)", "Im(\u03b5)"])
        self.preview.horizontalHeader().setStretchLastSection(True)
        self.preview.setEditTriggers(QtWidgets.QAbstractItemView.EditTrigger.NoEditTriggers)
        self.preview.setMinimumHeight(240)
        ## \brief Table shown by the preview (None if none).
        self.preview_table = None
        ## \brief Tabs of the view of the model and of the optical functions.
        self.side_tabs = QtWidgets.QTabWidget()
        self.side_tabs.addTab(self.view_panel, "Model")
        self.side_tabs.addTab(self.materials_panel, "Optical functions")
        ## \brief Whether no model is open (after File, Close).
        self.closed = False
        ## \brief Tabs of the settings.
        self.tabs = QtWidgets.QTabWidget()
        ## \brief Actions that need an open model.
        self.model_actions = []
        ## \brief Actions of the libraries of the view, by library.
        self.backend_actions = {}
        ## \brief Actions of the background colours, by colour (None: default; "other": chosen colour).
        self.background_actions = {}
        ## \brief Number of the latest update of the view.
        self.update_generation = 0
        ## \brief Worker thread of the update in progress (None if none).
        self.update_thread = None
        ## \brief Result of the last update, as (generation, result of `build_view()`).
        self.update_result = None
        ## \brief Whether the model changed while an update was in progress.
        self.update_pending = False
        ## \brief Timer that starts an update after the edits.
        self.update_timer = QtCore.QTimer(self)
        self.update_timer.setSingleShot(True)
        self.update_timer.setInterval(UPDATE_DELAY)
        self.update_timer.timeout.connect(lambda: self.start_update())
        ## \brief Timer that checks the worker thread.
        self.poll_timer = QtCore.QTimer(self)
        self.poll_timer.setInterval(100)
        self.poll_timer.timeout.connect(lambda: self.poll_update())
        for title, page in self.make_pages():
            self.tabs.addTab(page, title)
        top = QtWidgets.QSplitter(QtCore.Qt.Orientation.Horizontal)
        top.addWidget(self.tabs)
        top.addWidget(self.side_tabs)
        top.setStretchFactor(0, 3)
        top.setStretchFactor(1, 2)
        splitter = QtWidgets.QSplitter(QtCore.Qt.Orientation.Vertical)
        splitter.addWidget(top)
        splitter.addWidget(self.log_view)
        splitter.setStretchFactor(0, 4)
        splitter.setStretchFactor(1, 1)
        self.setCentralWidget(splitter)
        self.make_actions()
        self.resize(1400, 820)
        self.fill_fields()
        self.update_title()
        if path:
            self.open_path(path)
        else:
            self.log("INFO", "new model: a cluster of four spheres. Open a YAML configuration or edit the panels.")
        self.schedule_update()

    # ----- construction -----

    ## \brief Create the menus and the tool bar.
    def make_actions(self):
        ## \brief Create an action of the menus.
        def action(text, slot, shortcut=None, tip=""):
            act = QtGui.QAction(text, self)
            act.triggered.connect(slot)
            if shortcut is not None:
                act.setShortcut(shortcut)
            act.setStatusTip(tip)
            return act
        keys = QtGui.QKeySequence.StandardKey
        file_menu = self.menuBar().addMenu("&File")
        file_menu.addAction(action("&New", lambda checked=False: self.new_model(), keys.New, "Start a new model."))
        file_menu.addAction(action("&Open...", lambda checked=False: self.open_dialog(), keys.Open, "Open a YAML configuration."))
        save = action("&Save", lambda checked=False: self.save(), keys.Save, "Save the YAML configuration.")
        save_as = action("Save &as...", lambda checked=False: self.save_as(), keys.SaveAs, "Save the configuration in another file.")
        close = action("&Close", lambda checked=False: self.close_model(), keys.Close,
                       "Close the model and clear the panels.")
        for act in (save, save_as, close):
            file_menu.addAction(act)
        file_menu.addSeparator()
        file_menu.addAction(action("&Quit", lambda checked=False: self.close(), keys.Quit))
        model_menu = self.menuBar().addMenu("&Model")
        check = action("&Check", lambda checked=False: self.check_model(), None, "Check the settings.")
        build = action("&Build", lambda checked=False: self.build(), "Ctrl+B", "Build the model and estimate its requirements.")
        write = action("&Write input files", lambda checked=False: self.write_files(), "Ctrl+I", "Write the scatterer and geometry files.")
        export = action("&Export view...", lambda checked=False: self.export_view(), "Ctrl+E",
                        "Save the 3D view of the model as an image.")
        for act in (check, build, write):
            model_menu.addAction(act)
        model_menu.addSeparator()
        model_menu.addAction(export)
        self.model_actions = [save, save_as, close, check, build, write, export]
        settings_menu = self.menuBar().addMenu("&Settings")
        view_menu = settings_menu.addMenu("3D view library")
        group = QtGui.QActionGroup(self)
        group.setExclusive(True)
        available = gv.available_backends()
        for name, text in (("pyvista", "pyvista (pyvistaqt)"), ("matplotlib", "matplotlib")):
            act = QtGui.QAction(text, self)
            act.setCheckable(True)
            act.setEnabled(name in available)
            if name not in available:
                act.setStatusTip("%s is not installed."%("pyvistaqt" if name == "pyvista" else name))
            act.setChecked(name == self.view_panel.backend)
            act.triggered.connect(lambda checked=False, n=name: self.choose_backend(n))
            group.addAction(act)
            view_menu.addAction(act)
            self.backend_actions[name] = act
        background_menu = settings_menu.addMenu("3D view background")
        background_group = QtGui.QActionGroup(self)
        background_group.setExclusive(True)
        for text, colour in gv.BACKGROUNDS:
            act = QtGui.QAction(text, self)
            act.setCheckable(True)
            act.triggered.connect(lambda checked=False, c=colour: self.choose_background(c))
            background_group.addAction(act)
            background_menu.addAction(act)
            self.background_actions[colour] = act
        background_menu.addSeparator()
        other = QtGui.QAction("Other colour...", self)
        other.setCheckable(True)
        other.triggered.connect(lambda checked=False: self.choose_background_dialog())
        background_group.addAction(other)
        background_menu.addAction(other)
        self.background_actions["other"] = other
        self.check_background_action()
        settings_menu.addAction(action("COMPACT confirmation limit...", lambda checked=False: self.choose_compact_limit(),
                                       None, "Ask before the COMPACT generator erodes a lattice larger than this."))
        help_menu = self.menuBar().addMenu("&Help")
        help_menu.addAction(action("&About", lambda checked=False: self.about()))
        bar = self.addToolBar("Model")
        bar.setObjectName("model_toolbar")
        for act in (check, build, write):
            bar.addAction(act)
        self.statusBar()

    ## \brief Create the pages of the settings.
    #
    #  \return pages: `list(tuple(str, QWidget))` Titles and pages.
    def make_pages(self):
        pages = []
        groups = {}
        for title, group_title, fields in gc.PANELS:
            if title not in groups:
                groups[title] = []
                pages.append(title)
            groups[title].append((group_title, fields))
        result = []
        for title in pages:
            page = QtWidgets.QWidget()
            layout = QtWidgets.QVBoxLayout(page)
            for group_title, fields in groups[title]:
                box = QtWidgets.QGroupBox(group_title)
                form = QtWidgets.QFormLayout(box)
                for field in fields:
                    label = field.label + (" (%s)"%field.unit if field.unit else "")
                    widget = self.make_widget(field)
                    form.addRow(label, widget)
                    form.labelForField(widget).setToolTip(field.help)
                layout.addWidget(box)
            if title == "Materials":
                layout.addWidget(self.make_preview())
            result.append((title, self.scrolled(page, layout)))
            if title == "Particle":
                result.append(("Sphere types", self.make_types_page()))
                result.append(("Spheres", self.make_spheres_page()))
        return result

    ## \brief A page in a scroll area.
    #
    #  \param page: `QWidget` The page.
    #  \param layout: `QVBoxLayout` The layout of the page.
    #  \return area: `QScrollArea` The scroll area.
    def scrolled(self, page, layout):
        layout.addStretch(1)
        area = QtWidgets.QScrollArea()
        area.setWidgetResizable(True)
        area.setWidget(page)
        return area

    ## \brief Create the widget of a setting.
    #
    #  \param field: `nptm_gui_config.Field` The setting.
    #  \return widget: `QWidget` The widget.
    def make_widget(self, field):
        name = (field.section, field.key)
        self.fields[name] = field
        if field.kind == 'flag':
            widget = QtWidgets.QCheckBox()
            widget.toggled.connect(lambda checked, f=field: self.field_edited(f))
            editor = widget
        elif field.kind == 'choice':
            widget = QtWidgets.QComboBox()
            widget.addItems([gc.choice_text(field, c) for c in field.choices])
            widget.currentIndexChanged.connect(lambda index, f=field: self.field_edited(f))
            editor = widget
        elif field.kind == 'strs':
            browse = None
            on_select = None
            if field.key == 'dielec_file':
                browse = ("Add files...", lambda editor, f=field: self.browse_files(f))
                on_select = lambda editor, row: self.materials_panel.select_file(row + 1)
            widget = ListEditor(
                [field.label], lambda editor, row, f=field: self.field_edited(f),
                on_add=lambda editor, row, f=field: self.list_add(f, row),
                on_remove=lambda editor, row, f=field: self.list_remove(f, row),
                on_move=lambda editor, row, step, f=field: self.list_move(f, row, step),
                browse=browse, on_select=on_select)
            editor = widget
        elif field.kind == 'box':
            widget = BoxEditor(lambda f=field: self.field_edited(f))
            editor = widget
        else:
            editor = QtWidgets.QLineEdit()
            editor.editingFinished.connect(lambda f=field: self.field_edited(f))
            widget = editor
            if field.kind == 'folder':
                widget = QtWidgets.QWidget()
                row = QtWidgets.QHBoxLayout(widget)
                row.setContentsMargins(0, 0, 0, 0)
                row.addWidget(editor)
                browse = QtWidgets.QPushButton("Browse...")
                browse.clicked.connect(lambda checked=False, f=field: self.browse_folder(f))
                row.addWidget(browse)
                self.containers[name] = widget
        editor.setToolTip(field.help)
        self.widgets[name] = editor
        return widget

    ## \brief Create the preview of the file of optical functions chosen.
    #
    #  \return box: `QGroupBox` The group of the preview.
    def make_preview(self):
        box = QtWidgets.QGroupBox("Preview of the selected file")
        layout = QtWidgets.QVBoxLayout(box)
        layout.addWidget(self.preview_label)
        layout.addWidget(self.preview)
        return box

    ## \brief Show the file of optical functions chosen in the preview.
    #
    #  The file is the one selected in the list of the files (or in the
    #  Optical functions tab), with its data lines as read by the programs.
    def fill_preview(self):
        entry = self.materials_panel.current_entry()
        table = gmat.cached_table(entry['path']) if entry is not None else None
        if table is self.preview_table:
            return
        self.preview_table = table
        if table is None:
            self.preview_label.setText("Select a file in the list above to see its contents."
                                       if self.materials_panel.model is not None and
                                       gc.uses_files(self.materials_panel.model) else "")
            self.preview.setRowCount(0)
            return
        rows, note = gmat.preview_rows(table)
        self.preview_label.setText(note)
        self.preview.setRowCount(len(rows))
        self.preview.setVerticalHeaderLabels([str(line) for line, texts in rows])
        for i, (line, texts) in enumerate(rows):
            for j, text in enumerate(texts):
                self.preview.setItem(i, j, QtWidgets.QTableWidgetItem(text))
        self.preview.resizeColumnsToContents()

    ## \brief Create the page of the sphere types.
    #
    #  \return page: `QWidget` The page.
    def make_types_page(self):
        page = QtWidgets.QWidget()
        layout = QtWidgets.QVBoxLayout(page)
        note = QtWidgets.QLabel(
            "One row per sphere type; select a type to edit its layers. Layer radii: the fraction "
            "of the radius at the outer surface of each layer: positive, strictly increasing, up to 1 "
            "(for an inclusion, type 1 is the host sphere and also has the external coating of the "
            "aggregate, centred in the origin, the only fraction above 1). A type whose radii break "
            "these rules is marked as not valid: it cannot be given to new spheres, and the model is "
            "not built until the type is defined again. Materials: one for each odd layer (and the coating), "
            "the index of a file (1 is the first one) with tabulated "
            "optical functions, or the real and imaginary parts of the dielectric constant.")
        note.setWordWrap(True)
        layout.addWidget(note)
        layout.addWidget(self.types_editor, 2)
        layout.addWidget(self.layers_title)
        row = QtWidgets.QHBoxLayout()
        row.addWidget(self.radii_editor)
        row.addWidget(self.materials_editor)
        layout.addLayout(row, 3)
        return page

    ## \brief Create the page of the spheres.
    #
    #  \return page: `QWidget` The page.
    def make_spheres_page(self):
        page = QtWidgets.QWidget()
        layout = QtWidgets.QVBoxLayout(page)
        note = QtWidgets.QLabel(
            "One row per sphere: its type and the position of its centre. Random positions and "
            "types are generated when the model is built, with the settings of the Particle page; "
            "the table shows them (grey) after each build. Untick the switches to edit them. Add "
            "gives the new sphere the type selected in the table beside the view (click a Type row "
            "there), or the lowest type it can have; in an inclusion only the first sphere has type 1.")
        note.setWordWrap(True)
        layout.addWidget(note)
        row = QtWidgets.QHBoxLayout()
        self.random_positions.toggled.connect(lambda checked: self.random_toggled())
        self.random_types.toggled.connect(lambda checked: self.random_toggled())
        self.new_particle.clicked.connect(lambda checked=False: self.new_random_particle())
        row.addWidget(self.random_positions)
        row.addWidget(self.random_types)
        row.addWidget(self.new_particle)
        row.addStretch(1)
        row.addWidget(self.spheres_count)
        layout.addLayout(row)
        layout.addWidget(self.spheres_editor)
        bottom = QtWidgets.QHBoxLayout()
        self.remove_all.clicked.connect(lambda checked=False: self.spheres_remove_all())
        bottom.addWidget(self.remove_all)
        bottom.addWidget(QtWidgets.QLabel("Click a column title to sort the spheres by it (again: reverse)."))
        bottom.addStretch(1)
        layout.addLayout(bottom)
        return page

    # ----- model <-> widgets -----

    ## \brief Fill the widgets from the model.
    def fill_fields(self):
        self.loading = True
        try:
            self.invalid = {}
            self.invalid_rows = {}
            self.current_type = 0
            for name, field in self.fields.items():
                widget = self.widgets[name]
                value = gc.get_setting(self.model, field.section, field.key, field.default)
                if field.kind == 'flag':
                    widget.setChecked(int(value or 0) != 0)
                elif field.kind == 'choice':
                    text = gc.format_value(field, value)
                    index = widget.findText(text)
                    if index < 0:
                        widget.addItem(text)
                        index = widget.findText(text)
                        self.log("WARNING", "%s: \"%s\" is not one of the known values."%(field.label, text))
                    widget.setCurrentIndex(index)
                elif field.kind == 'strs':
                    widget.set_rows([[text] for text in gc.format_items(field, value)])
                elif field.kind == 'box':
                    widget.set_texts(gc.format_items(field, value))
                else:
                    widget.setText(gc.format_value(field, value))
                widget.setStyleSheet("")
            self.fill_types()
            self.fill_spheres()
        finally:
            self.loading = False
        self.update_enabled()

    ## \brief Fill the sphere types tables from the model.
    def fill_types(self):
        self.invalid_rows = {key: value for key, value in self.invalid_rows.items() if key[0] == 'sphere'}
        rows = gc.type_rows(self.model)
        self.types_editor.set_rows(
            [gc.format_type_row(row) for row in rows], labels=["Type %d"%(i + 1) for i in range(len(rows))])
        self.current_type = min(max(self.current_type, 0), len(rows) - 1)
        self.types_editor.select(self.current_type)
        for i in range(len(rows)):
            self.types_editor.mark(i, not gc.type_valid(self.model, i))
        self.fill_layers()

    ## \brief Fill the layer tables of the selected type from the model.
    def fill_layers(self):
        for key in [key for key in self.invalid_rows if key[0] in ('radii', 'materials')]:
            del self.invalid_rows[key]
        rows = gc.type_rows(self.model)
        if not rows:
            self.radii_editor.set_rows([])
            self.materials_editor.set_rows([])
            return
        t = self.current_type
        row = rows[t]
        app = gc.application(self.model)
        files = gc.uses_files(self.model)
        self.layers_title.setText("Layers of type %d"%(t + 1))
        labels = gc.radius_labels(app, t, row['layers'])
        radii = [str(v) for v in row['rad_frac']]
        self.radii_editor.set_rows(
            [[radii[i] if i < len(radii) else ""] for i in range(len(labels))], labels=labels)
        for index, message in gc.radii_problems(app, t, row['rad_frac']):
            self.radii_editor.mark(index, True)
        labels = gc.material_labels(app, files, t, row['layers'])
        columns = gc.material_columns(files)
        materials = gc.format_materials(row, files)
        self.materials_editor.set_rows(
            [materials[i] if i < len(materials) else [""] * len(columns) for i in range(len(labels))],
            labels=labels, columns=columns)

    ## \brief Fill the spheres table from the model.
    def fill_spheres(self):
        for key in [key for key in self.invalid_rows if key[0] == 'sphere']:
            del self.invalid_rows[key]
        table = gc.spheres_table(self.model, self.generated, self.overlapping, self.protruding)
        was_loading = self.loading
        self.loading = True
        try:
            if table['rows']:
                # Without spheres the configuration does not tell (empty
                # lists): the switches keep the choice of the user.
                self.random_positions.setChecked(table['random_positions'])
                self.random_types.setChecked(table['random_types'])
        finally:
            self.loading = was_loading
        self.spheres_editor.set_rows(table['rows'], labels=table['labels'], locked=table['locked'])
        self.spheres_count.setText(table['count'])
        count_widget = self.widgets.get(('particle_settings', 'n_spheres'), None)
        if count_widget is not None:
            count_widget.setText(str(len(table['rows'])))
            count_widget.setStyleSheet("")
            self.invalid.pop(('particle_settings', 'n_spheres'), None)
        self.random_positions.setEnabled(gc.positions_used(self.model))
        self.random_types.setEnabled(table['random_positions'])
        self.new_particle.setEnabled(table['random_positions'] or table['random_types'])
        self.update_add_caption()

    ## \brief Show the generated values and the overlaps in the spheres table.
    #
    #  Only the columns that cannot be edited and the row labels change, so
    #  that an edit in progress is kept.
    def refresh_spheres(self):
        table = gc.spheres_table(self.model, self.generated, self.overlapping, self.protruding)
        if len(table['rows']) != self.spheres_editor.table.rowCount():
            self.fill_spheres()
            return
        self.spheres_editor.update_texts(table['rows'], table['locked'], labels=table['labels'])
        self.spheres_count.setText(table['count'])

    ## \brief Read a setting from its widget into the model.
    #
    #  \param field: `nptm_gui_config.Field` The setting.
    #  \return changed: `bool` True if the value of the model changed.
    def read_field(self, field):
        name = (field.section, field.key)
        widget = self.widgets[name]
        try:
            if field.kind == 'flag':
                value = gc.parse_value(field, "1" if widget.isChecked() else "0")
            elif field.kind == 'choice':
                value = gc.parse_value(field, widget.currentText())
            elif field.kind == 'strs':
                value = gc.parse_items(field, [texts[0] for texts in widget.rows()])
            elif field.kind == 'box':
                value = gc.parse_items(field, widget.texts())
            else:
                value = gc.parse_value(field, widget.text())
        except ValueError as ex:
            if self.invalid.get(name, None) != str(ex):
                self.log("ERROR", str(ex))
            self.invalid[name] = str(ex)
            widget.setStyleSheet(INVALID_STYLE)
            return False
        self.invalid.pop(name, None)
        widget.setStyleSheet("")
        old = gc.get_setting(self.model, field.section, field.key, None)
        if old == value and type(old) == type(value):
            return False
        gc.set_setting(self.model, field.section, field.key, value)
        return True

    ## \brief Handle the edit of a setting.
    #
    #  \param field: `nptm_gui_config.Field` The setting.
    def field_edited(self, field):
        if self.loading:
            return
        if field.key == 'n_spheres':
            self.count_edited(field)
            return
        if self.read_field(field):
            self.set_dirty()
            if field.key in ('diel_flag', 'application'):
                self.fit_all_layers()
            self.update_enabled()

    ## \brief Handle the edit of the number of spheres: add or remove spheres.
    #
    #  \param field: `nptm_gui_config.Field` The setting (`n_spheres`).
    def count_edited(self, field):
        rows = gc.sphere_rows(self.model)
        random_positions, random_types = self.random_state()
        widget = self.widgets[(field.section, field.key)]
        try:
            count = gc.parse_value(field, widget.text())
            if count < 0:
                raise ValueError("%s: the number of spheres cannot be negative."%field.label)
        except ValueError as ex:
            if self.invalid.get((field.section, field.key), None) != str(ex):
                self.log("ERROR", str(ex))
            self.invalid[(field.section, field.key)] = str(ex)
            widget.setStyleSheet(INVALID_STYLE)
            return
        if count == len(rows):
            return
        rows = gc.resize_sphere_rows(rows, count, self.model, self.view_panel.selected_type)
        gc.set_sphere_rows(self.model, rows, random_positions, random_types)
        self.set_dirty()
        self.fill_spheres()

    ## \brief Fit the layer lists of every type to the materials setting.
    #
    #  Called when `diel_flag` or the application changes, which change the
    #  numbers of layer radii and materials of the types.
    def fit_all_layers(self):
        rows = gc.type_rows(self.model)
        fitted = [gc.fit_layers(row, self.model, i) for i, row in enumerate(rows)]
        if fitted != rows:
            gc.set_type_rows(self.model, fitted)
            self.log("INFO", "the layer radii and materials of the sphere types were fitted to the new "
                     "settings: check them in the Sphere types page.")
        self.fill_types()
        self.fill_spheres()

    # ----- lists of strings -----

    ## \brief Add an item to a list setting, after the selected one.
    #
    #  \param field: `nptm_gui_config.Field` The setting.
    #  \param row: `int` The selected item (-1 for none).
    def list_add(self, field, row):
        editor = self.widgets[(field.section, field.key)]
        rows = editor.rows()
        position = row + 1 if row >= 0 else len(rows)
        rows.insert(position, [""])
        editor.set_rows(rows)
        editor.select(position)
        self.log("INFO", "%s: write the new item in the selected row."%field.label)

    ## \brief Remove the selected item of a list setting.
    #
    #  \param field: `nptm_gui_config.Field` The setting.
    #  \param row: `int` The selected item (-1 for none).
    def list_remove(self, field, row):
        editor = self.widgets[(field.section, field.key)]
        rows = editor.rows()
        if not 0 <= row < len(rows):
            return
        del rows[row]
        editor.set_rows(rows)
        if field.key == 'dielec_file':
            self.renumber_files(lambda index: index if index <= row else (index - 1 if index > row + 1 else None))
        self.field_edited(field)

    ## \brief Move the selected item of a list setting.
    #
    #  \param field: `nptm_gui_config.Field` The setting.
    #  \param row: `int` The selected item (-1 for none).
    #  \param step: `int` -1 to move it up, +1 down.
    def list_move(self, field, row, step):
        editor = self.widgets[(field.section, field.key)]
        rows = editor.rows()
        other = row + step
        if not (0 <= row < len(rows) and 0 <= other < len(rows)):
            return
        rows[row], rows[other] = rows[other], rows[row]
        editor.set_rows(rows)
        editor.select(other)
        if field.key == 'dielec_file':
            a, b = row + 1, other + 1
            self.renumber_files(lambda index: b if index == a else (a if index == b else index))
        self.field_edited(field)

    ## \brief Change the file indices of the materials after the files list changed.
    #
    #  \param mapping: `callable(int)` New index of an old one (None if its
    #  file was removed).
    def renumber_files(self, mapping):
        dielec_id = gc.get_setting(self.model, 'particle_settings', 'dielec_id', []) or []
        lost = False
        new_ids = []
        for materials in dielec_id:
            new = []
            for index in materials:
                value = mapping(int(index))
                if value is None:
                    lost = True
                    value = int(index)
                new.append(value)
            new_ids.append(new)
        if new_ids != dielec_id:
            gc.set_setting(self.model, 'particle_settings', 'dielec_id', new_ids)
            self.set_dirty()
            self.log("INFO", "the file indices of the materials follow the new order of the files.")
        if lost:
            self.log("WARNING", "some materials used the removed file: check the Sphere types page.")
        self.fill_layers()

    ## \brief Choose files of optical functions and add them to the list.
    #
    #  The files are stored relative to the folder of the files when they are
    #  inside it.
    #
    #  \param field: `nptm_gui_config.Field` The setting.
    def browse_files(self, field):
        base = self.base_folder()
        with gc.in_folder(base):
            folder = os.path.abspath(str(gc.get_setting(self.model, 'material_settings', 'dielec_path', ".")))
        paths, selected = QtWidgets.QFileDialog.getOpenFileNames(
            self, "Files of optical functions", folder, "CSV files (*.csv);;All files (*)")
        if not paths:
            return
        editor = self.widgets[(field.section, field.key)]
        rows = [texts for texts in editor.rows() if texts[0].strip() != ""]
        for path in paths:
            relative = os.path.relpath(path, folder)
            rows.append([path if relative.startswith("..") else relative])
        editor.set_rows(rows)
        self.field_edited(field)

    # ----- sphere types -----

    ## \brief Handle the selection of a sphere type.
    #
    #  \param row: `int` The selected type.
    def type_selected(self, row):
        if row >= 0 and row != self.current_type:
            self.current_type = row
            self.fill_layers()

    ## \brief Handle the edit of a row of the sphere types table.
    #
    #  \param row: `int` The row.
    def type_edited(self, row):
        if self.loading:
            return
        rows = gc.type_rows(self.model)
        texts = self.types_editor.rows()[row]
        try:
            parsed = gc.parse_type_row(texts, rows[row], self.model, row)
        except ValueError as ex:
            self.row_problem(self.types_editor, ('types', row), "type %d: %s"%(row + 1, str(ex)))
            return
        self.row_problem(self.types_editor, ('types', row), None)
        if parsed['radius'] != rows[row]['radius'] or parsed['layers'] != rows[row]['layers']:
            rows[row] = parsed
            gc.set_type_rows(self.model, rows)
            self.set_dirty()
            self.current_type = row
            self.fill_layers()

    ## \brief Add a sphere type (a copy of the selected or of the last one).
    #
    #  \param row: `int` The selected type (-1 for none).
    def type_add(self, row):
        rows = gc.type_rows(self.model)
        source = rows[row] if 0 <= row < len(rows) else rows[-1]
        rows.append(gc.fit_layers(source, self.model, len(rows)))
        gc.set_type_rows(self.model, rows)
        self.set_dirty()
        self.current_type = len(rows) - 1
        self.fill_types()

    ## \brief Remove the selected sphere type.
    #
    #  The spheres of a higher type keep their types; those of the removed
    #  type become of type 1.
    #
    #  \param row: `int` The selected type (-1 for none).
    def type_remove(self, row):
        rows = gc.type_rows(self.model)
        if not 0 <= row < len(rows):
            return
        if len(rows) == 1:
            self.log("ERROR", "the particle needs at least one sphere type.")
            return
        del rows[row]
        if row == 0:
            rows[0] = gc.fit_layers(rows[0], self.model, 0)
        gc.set_type_rows(self.model, rows)
        removed = row + 1
        types = gc.get_setting(self.model, 'particle_settings', 'sph_types', []) or []
        if removed in types:
            self.log("WARNING", "the spheres of the removed type %d are now of type 1."%removed)
        gc.set_setting(self.model, 'particle_settings', 'sph_types',
                       [1 if t == removed else (t - 1 if t > removed else t) for t in types])
        self.set_dirty()
        self.fill_types()
        self.fill_spheres()

    ## \brief Handle the edit of a layer radius of the selected type.
    #
    #  \param row: `int` The row.
    def radius_edited(self, row):
        if self.loading:
            return
        try:
            values = gc.parse_radii([texts[0] for texts in self.radii_editor.rows()])
        except ValueError as ex:
            self.row_problem(self.radii_editor, ('radii', row), "type %d, %s"%(self.current_type + 1, str(ex)))
            return
        for key in [key for key in self.invalid_rows if key[0] == 'radii']:
            self.row_problem(self.radii_editor, key, None)
        # The radii are stored also when they break the rules: the type is
        # then not valid (marked, not given to new spheres, reported by the
        # checks, so the view is not updated) until it is defined again.
        problems = gc.radii_problems(gc.application(self.model), self.current_type, values)
        bad = [index for index, message in problems]
        rows = gc.type_rows(self.model)
        if rows[self.current_type]['rad_frac'] != values:
            rows[self.current_type]['rad_frac'] = values
            gc.set_type_rows(self.model, rows)
            for index, message in problems:
                self.log("ERROR", "type %d, %s"%(self.current_type + 1, message))
            self.set_dirty()
        for i in range(len(values)):
            self.radii_editor.mark(i, i in bad)
        self.types_editor.mark(self.current_type, not gc.type_valid(self.model, self.current_type))

    ## \brief Handle the edit of a material of the selected type.
    #
    #  \param row: `int` The row.
    def material_edited(self, row):
        if self.loading:
            return
        files = gc.uses_files(self.model)
        try:
            values = gc.parse_materials(self.materials_editor.rows(), files)
        except ValueError as ex:
            self.row_problem(self.materials_editor, ('materials', row), "type %d, %s"%(self.current_type + 1, str(ex)))
            return
        for key in [key for key in self.invalid_rows if key[0] == 'materials']:
            self.row_problem(self.materials_editor, key, None)
        rows = gc.type_rows(self.model)
        if rows[self.current_type]['materials'] != values:
            rows[self.current_type]['materials'] = values
            gc.set_type_rows(self.model, rows)
            self.set_dirty()

    ## \brief Record, or clear, the problem of a table row.
    #
    #  \param editor: `ListEditor` The table.
    #  \param key: `tuple(str, int)` Table name and row.
    #  \param message: `str` The problem (None to clear it).
    def row_problem(self, editor, key, message):
        if message is None:
            if key in self.invalid_rows:
                del self.invalid_rows[key]
            editor.mark(key[1], False)
            return
        if self.invalid_rows.get(key, None) != message:
            self.log("ERROR", message)
        self.invalid_rows[key] = message
        editor.mark(key[1], True)

    # ----- spheres -----

    ## \brief Handle the random positions and random types switches.
    #
    #  Unticking a switch keeps the values of the last build (the particle
    #  in the view) in the table, with a warning about overlaps.
    def random_toggled(self):
        if self.loading:
            return
        rows = gc.sphere_rows(self.model)
        was_positions = gc.is_random(self.model)
        was_types = len(gc.get_setting(self.model, 'particle_settings', 'sph_types', []) or []) == 0
        random_positions = self.random_positions.isChecked()
        random_types = self.random_types.isChecked() and random_positions
        generated = self.generated
        fixed = []
        if not random_positions and was_positions:
            if generated:
                if len(generated) < len(rows):
                    self.log("WARNING", "only %d of the %d spheres were placed: the others are removed."%(
                        len(generated), len(rows)))
                rows = [dict(sphere) for sphere in generated]
                fixed.append("positions")
                if was_types:
                    fixed.append("types")
            else:
                rows = gc.line_positions(rows, self.model)
                self.log("INFO", "no particle built yet: the spheres are placed in a row along x.")
        if not random_types and was_types and "types" not in fixed:
            if generated and len(generated) >= len(rows):
                rows = [dict(row, type=generated[i]['type']) for i, row in enumerate(rows)]
                fixed.append("types")
                if random_positions:
                    self.log("INFO", "the types of the last particle are kept; the positions will be "
                             "generated again for these types.")
        if not random_types:
            rows = [dict(row, type=row['type'] if row['type'] is not None else 1) for row in rows]
        gc.set_sphere_rows(self.model, rows, random_positions, random_types)
        self.generated = None if not (random_positions or random_types) else self.generated
        self.set_dirty()
        self.fill_spheres()
        self.update_enabled()
        if fixed:
            message = ("The %s of the last particle are now in the table and can be edited. Changing a "
                       "type or a position may make spheres overlap: Check (Model menu) and the view "
                       "report the overlaps that would stop np_cluster and np_inclusion (and the spheres "
                       "outside the coating of an inclusion)."%" and ".join(fixed))
            self.log("WARNING", message)
            QtWidgets.QMessageBox.warning(self, "Random particle fixed", message)

    ## \brief Draw a new random particle: choose a new seed.
    def new_random_particle(self):
        field = self.fields[('system_settings', 'rnd_seed')]
        seed = random.SystemRandom().randint(1, 2 ** 31 - 1)
        self.widgets[('system_settings', 'rnd_seed')].setText(str(seed))
        self.field_edited(field)
        self.log("INFO", "new random seed: %d."%seed)

    ## \brief Handle the edit of a row of the spheres table.
    #
    #  \param row: `int` The row.
    def sphere_edited(self, row):
        if self.loading:
            return
        random_positions = gc.is_random(self.model) or not gc.positions_used(self.model)
        random_types = len(gc.get_setting(self.model, 'particle_settings', 'sph_types', []) or []) == 0
        try:
            parsed = gc.parse_sphere_row(self.spheres_editor.rows()[row], random_positions, random_types)
            problem = None if random_types else gc.sphere_type_problem(self.model, row, parsed['type'])
            if problem is not None:
                raise ValueError(problem[len("Type: "):] if problem.startswith("Type: ") else problem)
        except ValueError as ex:
            self.row_problem(self.spheres_editor, ('sphere', row), "sphere %d: %s"%(row + 1, str(ex)))
            return
        self.row_problem(self.spheres_editor, ('sphere', row), None)
        rows = gc.sphere_rows(self.model)
        if rows[row] != parsed:
            rows[row] = parsed
            gc.set_sphere_rows(self.model, rows, random_positions, random_types)
            self.set_dirty()

    ## \brief Add a sphere after the last one.
    #
    #  The new sphere has the type selected in the table beside the view, if
    #  it is legal, otherwise the lowest legal type (see
    #  `nptm_gui_config.new_sphere_type()`).
    #
    #  \param row: `int` The selected sphere (not used).
    def sphere_add(self, row):
        rows = gc.sphere_rows(self.model)
        random_positions, random_types = self.random_state()
        if not random_types and gc.new_sphere_type(self.model, len(rows), self.view_panel.selected_type) is None:
            self.log("WARNING", "no type can be given to a new sphere: the types must have valid layer radii "
                     "and, in an inclusion, type 1 is the host sphere; add or fix a sphere type on the Sphere "
                     "types page.")
            return
        rows = gc.resize_sphere_rows(rows, len(rows) + 1, self.model, self.view_panel.selected_type)
        gc.set_sphere_rows(self.model, rows, random_positions, random_types)
        self.set_dirty()
        self.fill_spheres()
        self.spheres_editor.select(len(rows) - 1)

    ## \brief Show the type of the next sphere on the Add button of the Spheres page.
    def update_add_caption(self):
        button = self.spheres_editor.buttons.get("Add")
        if button is None:
            return
        rows = gc.sphere_rows(self.model)
        random_positions, random_types = self.random_state()
        sphere_type = None if random_types else gc.new_sphere_type(self.model, len(rows), self.view_panel.selected_type)
        if random_types:
            button.setText("Add (random type)")
        elif sphere_type is None:
            button.setText("Add")
        else:
            button.setText("Add (type %d)"%sphere_type)
        button.setEnabled(random_types or sphere_type is not None)

    ## \brief Whether the positions and the types of the spheres are random.
    #
    #  From the configuration; without spheres (empty lists, which the
    #  configuration reads as random), from the switches.
    #
    #  \return state: `tuple(bool, bool)` Random positions, random types.
    def random_state(self):
        if gc.sphere_rows(self.model):
            return (gc.is_random(self.model),
                    len(gc.get_setting(self.model, 'particle_settings', 'sph_types', []) or []) == 0)
        positions = self.random_positions.isChecked()
        return (positions, positions and self.random_types.isChecked())

    ## \brief Remove all the spheres, after a confirmation.
    def spheres_remove_all(self):
        rows = gc.sphere_rows(self.model)
        if not rows:
            return
        buttons = QtWidgets.QMessageBox.StandardButton
        answer = QtWidgets.QMessageBox.question(
            self, "Remove all", "Remove all the %d spheres?"%len(rows), buttons.Yes | buttons.Cancel)
        if answer != buttons.Yes:
            return
        gc.set_sphere_rows(self.model, [], gc.is_random(self.model),
                           len(gc.get_setting(self.model, 'particle_settings', 'sph_types', []) or []) == 0)
        self.generated = None
        self.overlapping = set()
        self.protruding = set()
        self.set_dirty()
        self.fill_spheres()
        self.log("INFO", "all the spheres removed: Add places the first one at the origin.")

    ## \brief Sort the spheres by a column (a second click reverses the order).
    #
    #  The order of the spheres changes in the configuration. Random values
    #  cannot be sorted; the host sphere of an inclusion stays first.
    #
    #  \param column: `int` Column of the spheres table (0 type, 1 x, 2 y, 3 z).
    def spheres_sort(self, column):
        table = gc.spheres_table(self.model, self.generated, self.overlapping, self.protruding)
        if column in table['locked']:
            self.log("INFO", "random values cannot be sorted: untick the random switches to fix them first.")
            return
        descending = self.spheres_order == (column, False)
        rows = gc.sort_sphere_rows(gc.sphere_rows(self.model), column, descending,
                                   keep_first=(gc.application(self.model) == "INCLUSION"))
        self.spheres_order = (column, descending)
        gc.set_sphere_rows(self.model, rows, table['random_positions'], table['random_types'])
        self.set_dirty()
        self.fill_spheres()
        order = QtCore.Qt.SortOrder.DescendingOrder if descending else QtCore.Qt.SortOrder.AscendingOrder
        self.spheres_editor.table.horizontalHeader().setSortIndicatorShown(True)
        self.spheres_editor.table.horizontalHeader().setSortIndicator(column, order)
        self.log("INFO", "spheres sorted by %s, %s."%(gc.sphere_columns()[column][0],
                                                      "decreasing" if descending else "increasing"))

    ## \brief Remove the selected sphere.
    #
    #  \param row: `int` The selected sphere (-1 for none).
    def sphere_remove(self, row):
        rows = gc.sphere_rows(self.model)
        if not 0 <= row < len(rows):
            return
        if len(rows) == 1:
            self.log("ERROR", "the particle needs at least one sphere.")
            return
        del rows[row]
        gc.set_sphere_rows(self.model, rows, gc.is_random(self.model),
                           len(gc.get_setting(self.model, 'particle_settings', 'sph_types', []) or []) == 0)
        self.set_dirty()
        self.fill_spheres()

    ## \brief Move the selected sphere up or down in the list.
    #
    #  \param row: `int` The selected sphere (-1 for none).
    #  \param step: `int` -1 to move it up, +1 down.
    def sphere_move(self, row, step):
        rows = gc.sphere_rows(self.model)
        other = row + step
        if not (0 <= row < len(rows) and 0 <= other < len(rows)):
            return
        rows[row], rows[other] = rows[other], rows[row]
        gc.set_sphere_rows(self.model, rows, gc.is_random(self.model),
                           len(gc.get_setting(self.model, 'particle_settings', 'sph_types', []) or []) == 0)
        self.set_dirty()
        self.fill_spheres()
        self.spheres_editor.select(other)

    ## \brief Enable the widgets of the settings that the model uses.
    def update_enabled(self):
        for name, field in self.fields.items():
            used = field.is_used(self.model)
            self.widgets[name].setEnabled(used)
            if name in self.containers:
                self.containers[name].setEnabled(used)

    ## \brief Read every widget into the model.
    #
    #  \return problems: `list(str)` The messages of the fields and table
    #  rows that are not valid.
    def read_all(self):
        changed = False
        for field in self.fields.values():
            if field.key == 'n_spheres':
                # Through the spheres table, which adds or removes spheres.
                self.count_edited(field)
                continue
            changed = self.read_field(field) or changed
        if changed:
            self.set_dirty()
            self.update_enabled()
        return list(self.invalid.values()) + list(self.invalid_rows.values())

    # ----- files -----

    ## \brief Mark the configuration as changed, and update the view.
    def set_dirty(self):
        self.schedule_update()
        self.update_add_caption()
        if not self.dirty:
            self.dirty = True
            self.update_title()

    ## \brief Show the file name and the unsaved changes in the title.
    def update_title(self):
        if self.closed:
            self.setWindowTitle("No model - NP_TMcode model builder")
            return
        name = os.path.basename(self.path) if self.path else "New model"
        self.setWindowTitle("%s%s - NP_TMcode model builder"%(name, " *" if self.dirty else ""))

    ## \brief Ask what to do with unsaved changes.
    #
    #  \return proceed: `bool` True if the current model can be discarded.
    def confirm_discard(self):
        if not self.dirty:
            return True
        buttons = QtWidgets.QMessageBox.StandardButton
        answer = QtWidgets.QMessageBox.question(
            self, "Unsaved changes", "Save the changes to the configuration?",
            buttons.Save | buttons.Discard | buttons.Cancel)
        if answer == buttons.Save:
            return self.save()
        return answer == buttons.Discard

    ## \brief Enable or disable the panels and actions that need a model.
    #
    #  \param open_model: `bool` Whether a model is open.
    def set_model_open(self, open_model):
        self.closed = not open_model
        self.tabs.setEnabled(open_model)
        for act in self.model_actions:
            act.setEnabled(open_model)

    ## \brief Close the model: clear the panels, the view and the table.
    #
    #  The settings show the defaults, disabled, until New or Open.
    def close_model(self):
        if self.closed or not self.confirm_discard():
            return
        self.update_timer.stop()
        self.update_generation += 1
        self.model = gc.new_config()
        self.path = None
        self.dirty = False
        self.generated = None
        self.overlapping = set()
        self.protruding = set()
        self.fill_fields()
        self.set_model_open(False)
        self.view_panel.clear()
        self.materials_panel.clear()
        self.view_panel.set_status("No model: use File, New or Open.")
        self.update_title()
        self.log("INFO", "model closed.")

    ## \brief Lattice size above which the COMPACT generator asks first.
    #
    #  \return limit: `int` The number of lattice spheres (preference
    #  `compact/confirm_above`, default `COMPACT_CONFIRM_ABOVE`).
    def compact_limit(self):
        try:
            return int(self.settings.value("compact/confirm_above", COMPACT_CONFIRM_ABOVE))
        except Exception:
            return COMPACT_CONFIRM_ABOVE

    ## \brief Choose the lattice size above which the COMPACT generator asks first.
    def choose_compact_limit(self):
        value, accepted = QtWidgets.QInputDialog.getInt(
            self, "COMPACT confirmation limit",
            "Ask before building a COMPACT particle from a lattice of more than this number of spheres:",
            self.compact_limit(), 0, 10000000, 100)
        if accepted:
            try:
                self.settings.setValue("compact/confirm_above", int(value))
            except Exception:
                pass
            self.compact_answers = {}
            self.log("INFO", "the COMPACT generator asks first above %d lattice spheres."%value)

    ## \brief Ask before a COMPACT particle from a large lattice.
    #
    #  The answer is remembered for the same sphere radius and maximum
    #  radius, unless `ask_again`.
    #
    #  \param ask_again: `bool` Whether to ask even if the question was answered.
    #  \return proceed: `bool` True if the model can be built.
    def confirm_compact(self, ask_again=False):
        try:
            key = (float(self.model['particle_settings']['radii'][0]), float(self.model['particle_settings']['max_rad']))
        except (KeyError, IndexError, TypeError, ValueError):
            return True
        if key in self.compact_answers and not ask_again:
            return self.compact_answers[key]
        size = gv.compact_size(self.model)
        if size <= self.compact_limit():
            return True
        buttons = QtWidgets.QMessageBox.StandardButton
        answer = QtWidgets.QMessageBox.question(
            self, "Large COMPACT lattice",
            "The COMPACT generator will fill the maximum radius with %d spheres and erode them one by one: "
            "this may take a while. Build the particle?\n\n(A smaller maximum radius or larger spheres "
            "make the lattice smaller; the limit is in the Settings menu.)"%size,
            buttons.Yes | buttons.No)
        self.compact_answers[key] = (answer == buttons.Yes)
        return self.compact_answers[key]

    ## \brief Library of the view saved in the preferences.
    #
    #  \return backend: `str` `pyvista`, `matplotlib`, or None if none was saved.
    def saved_backend(self):
        try:
            value = self.settings.value("view/backend", None)
        except Exception:
            return None
        return value if value in gv.BACKENDS else None

    ## \brief Draw the view with another library, and remember the choice.
    #
    #  \param name: `str` `pyvista` or `matplotlib`.
    def choose_backend(self, name):
        if name == self.view_panel.backend:
            return
        backend = self.view_panel.set_backend(name)
        for other, act in self.backend_actions.items():
            act.setChecked(other == backend)
        if backend != name:
            self.log("ERROR", "the %s view could not start: see the view panel."%name)
            return
        try:
            self.settings.setValue("view/backend", name)
        except Exception:
            pass
        self.log("INFO", "the 3D view uses %s."%name)

    ## \brief Background of the view saved in the preferences.
    #
    #  \return colour: `str` The colour, as `#rrggbb`, or None for the default of the library.
    def saved_background(self):
        try:
            value = self.settings.value("view/background", "")
        except Exception:
            return None
        return value if gv.is_colour(value) else None

    ## \brief Check the menu entry of the background in use.
    def check_background_action(self):
        colour = self.view_panel.background
        key = colour if colour in self.background_actions else "other"
        for name, act in self.background_actions.items():
            act.setChecked(name == key)

    ## \brief Change the background of the view, and remember the choice.
    #
    #  \param colour: `str` The colour, as `#rrggbb` (None for the default of the library).
    def choose_background(self, colour):
        self.view_panel.set_background(colour)
        self.check_background_action()
        try:
            self.settings.setValue("view/background", colour or "")
        except Exception:
            pass
        self.log("INFO", "the background of the 3D view is %s."%(colour or "the default of the library"))

    ## \brief Choose a background colour of the view in the colour dialog.
    def choose_background_dialog(self):
        initial = QtGui.QColor(self.view_panel.background or gv.MATPLOTLIB_BACKGROUND)
        colour = QtWidgets.QColorDialog.getColor(initial, self, "Background of the 3D view")
        name = colour.name() if colour.isValid() else None
        if gv.is_colour(name):
            self.choose_background(name)
        else:
            # Cancelled: the menu shows the background in use again.
            self.check_background_action()

    ## \brief Save the 3D view of the model as an image.
    def export_view(self):
        panel = self.view_panel
        if not panel.can_export():
            self.log("ERROR", "there is no view of the model to export: build the model first%s."%(
                "" if panel.backend else ", with pyvistaqt or matplotlib installed"))
            return
        if self.path:
            name = os.path.splitext(self.path)[0] + "_view.png"
        else:
            name = os.path.join(os.getcwd(), "model_view.png")
        path, selected = QtWidgets.QFileDialog.getSaveFileName(
            self, "Export the view", name, gv.export_filter(panel.drawing_backend()))
        if not path:
            return
        try:
            path = gv.export_path(path, panel.drawing_backend(), selected)
            panel.export(path)
        except Exception as ex:
            self.log("ERROR", "the view could not be saved in %s: %s"%(path, ex))
            return
        self.log("INFO", "view saved in %s."%path)

    ## \brief Start a new model.
    def new_model(self):
        if not self.confirm_discard():
            return
        self.set_model_open(True)
        self.view_panel.keep_view = False
        self.generated = None
        self.overlapping = set()
        self.protruding = set()
        self.model = gc.new_config()
        self.path = None
        self.dirty = False
        self.fill_fields()
        self.update_title()
        self.log("INFO", "new model.")
        self.schedule_update()

    ## \brief Choose a YAML configuration and open it.
    def open_dialog(self):
        if not self.confirm_discard():
            return
        folder = os.path.dirname(self.path) if self.path else os.getcwd()
        path, selected = QtWidgets.QFileDialog.getOpenFileName(
            self, "Open configuration", folder, "YAML files (*.yml *.yaml);;All files (*)")
        if path:
            self.open_path(path)

    ## \brief Open a YAML configuration.
    #
    #  \param path: `str` The file.
    #  \return success: `bool` True if the file was opened.
    def open_path(self, path):
        try:
            model = gc.complete_config(nptm_model.read_config(path))
            gc.type_rows(model)
        except (ModelError, OSError) as ex:
            self.log("ERROR", str(ex))
            QtWidgets.QMessageBox.critical(self, "Open configuration", str(ex))
            return False
        except (ValueError, TypeError, AttributeError) as ex:
            message = "%s: the sphere types are not understood (%s)."%(path, str(ex))
            self.log("ERROR", message)
            QtWidgets.QMessageBox.critical(self, "Open configuration", message)
            return False
        upgraded = gc.upgrade_materials(model)
        self.set_model_open(True)
        self.view_panel.keep_view = False
        self.generated = None
        self.overlapping = set()
        self.protruding = set()
        self.model = model
        self.path = os.path.abspath(path)
        self.dirty = len(upgraded) > 0
        self.fill_fields()
        self.update_title()
        self.log("INFO", "opened %s."%self.path)
        for message in upgraded:
            self.log("WARNING", message + " Save the configuration to keep the change.")
        self.schedule_update()
        return True

    ## \brief Save the configuration in its file.
    #
    #  \return success: `bool` True if the configuration was saved.
    def save(self):
        if self.path is None:
            return self.save_as()
        return self.save_path(self.path)

    ## \brief Choose a file and save the configuration in it.
    #
    #  \return success: `bool` True if the configuration was saved.
    def save_as(self):
        folder = self.path if self.path else os.path.join(os.getcwd(), "model.yml")
        path, selected = QtWidgets.QFileDialog.getSaveFileName(
            self, "Save configuration", folder, "YAML files (*.yml *.yaml);;All files (*)")
        if not path:
            return False
        return self.save_path(path)

    ## \brief Save the configuration in a file.
    #
    #  The comments of an opened file are not kept.
    #
    #  \param path: `str` The file.
    #  \return success: `bool` True if the configuration was saved.
    def save_path(self, path):
        problems = self.read_all()
        if problems:
            self.log("WARNING", "fields with values that are not valid keep their previous values in the file.")
        try:
            nptm_model.write_config(self.model, path)
        except (OSError, ModelError) as ex:
            self.log("ERROR", "could not save %s: %s"%(path, str(ex)))
            QtWidgets.QMessageBox.critical(self, "Save configuration", str(ex))
            return False
        self.path = os.path.abspath(path)
        self.dirty = False
        self.update_title()
        self.log("INFO", "saved %s."%self.path)
        return True

    ## \brief Choose the folder of a setting.
    #
    #  The folder is stored relative to the folder of the YAML file when
    #  it is inside it.
    #
    #  \param field: `nptm_gui_config.Field` The setting.
    def browse_folder(self, field):
        base = os.path.dirname(self.path) if self.path else os.getcwd()
        current = os.path.join(base, self.widgets[(field.section, field.key)].text())
        folder = QtWidgets.QFileDialog.getExistingDirectory(self, field.label, current)
        if not folder:
            return
        relative = os.path.relpath(folder, base)
        if not relative.startswith(".."):
            folder = relative
        self.widgets[(field.section, field.key)].setText(folder)
        self.field_edited(field)

    # ----- model -----

    ## \brief Folder that the paths of the configuration are relative to.
    #
    #  \return folder: `str` The folder of the YAML file, or the current one.
    def base_folder(self):
        return os.path.dirname(self.path) if self.path else os.getcwd()

    ## \brief Check the settings and log the problems.
    #
    #  \return success: `bool` True if no problem was found.
    def check_settings(self):
        problems = self.read_all() + gc.check_config(self.model)
        for problem in problems:
            self.log("ERROR", problem)
        return not problems

    ## \brief Check the settings and the particle (Model, Check).
    #
    #  After the settings, the model is built (without writing files) to
    #  report the problems of the back end and the overlaps that would stop
    #  the programs.
    #
    #  \return success: `bool` True if no problem was found: the overlaps
    #  larger than the tolerance and the spheres of an inclusion outside
    #  its coating are errors.
    def check_model(self):
        if not self.check_settings():
            return False
        if not self.confirm_compact(ask_again=True):
            return False
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
        try:
            result = gv.build_view(gc.complete_config(self.model), self.base_folder())
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        for level, text in result['messages']:
            self.log(level, text)
        file_problems = gmat.file_problems(self.model, self.base_folder())
        for level, text in file_problems:
            self.log(level, text)
        if result['error'] is not None:
            self.log("ERROR", result['error'])
            self.update_generation += 1
            self.show_update(result)
            return False
        nptm_model.report_overlaps(result['overlaps'], log=self.log)
        nptm_model.report_protrusions(result['protrusions'], log=self.log)
        self.update_generation += 1
        self.show_update(result)
        if not nptm_model.geometry_valid(result['overlaps'], result['protrusions']):
            return False
        if not file_problems:
            self.log("INFO", "no problems found in the settings, the optical functions and the particle.")
        return True

    ## \brief Build the model, logging its summary and requirements.
    #
    #  \return confs: `tuple` The scatterer and geometry configurations
    #  (None, None if the model could not be built). A particle with spheres
    #  that overlap or protrude from the coating of an inclusion is built
    #  and shown, but `geometry_ok` is false.
    def build(self):
        self.geometry_ok = False
        if not self.check_settings():
            return (None, None)
        if not self.confirm_compact(ask_again=True):
            self.log("INFO", "the large COMPACT lattice was not confirmed: the model was not built.")
            return (None, None)
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.CursorShape.WaitCursor)
        try:
            with gv.BUILD_LOCK, gc.in_folder(self.base_folder()):
                sconf, gconf = nptm_model.build_model(gc.build_config(self.model), log=self.log)
                estimates = nptm_model.estimate_resources(self.model, gconf, sconf)
        except ModelError as ex:
            self.log("ERROR", str(ex))
            return (None, None)
        except Exception as ex:
            self.log("ERROR", "internal error of the model builder: %s"%repr(ex))
            return (None, None)
        finally:
            QtWidgets.QApplication.restoreOverrideCursor()
        nptm_model.report_summary(sconf, gconf, log=self.log)
        nptm_model.report_resources(estimates, log=self.log)
        overlaps = nptm_model.find_overlaps(sconf, gconf)
        protrusions = nptm_model.find_protrusions(sconf, gconf)
        nptm_model.report_overlaps(overlaps, log=self.log)
        nptm_model.report_protrusions(protrusions, log=self.log)
        self.geometry_ok = nptm_model.geometry_valid(overlaps, protrusions)
        self.update_generation += 1
        self.show_update({
            'sconf': sconf, 'gconf': gconf, 'estimates': estimates, 'scene': gv.scene(sconf, gconf, gv.generator_limits(self.model)),
            'rows': gv.summary_rows(sconf, gconf, estimates, overlaps, protrusions), 'overlaps': overlaps,
            'protrusions': protrusions, 'generated': gc.generated_spheres(sconf, gconf), 'messages': [], 'error': None
        })
        return (sconf, gconf)

    # ----- view -----

    ## \brief Update the view after a change, if it updates automatically.
    def schedule_update(self):
        self.update_generation += 1
        if self.closed:
            return
        if self.view_panel.auto.isChecked():
            self.update_timer.start()
        else:
            self.view_panel.set_status("The view is not up to date: press Update.", "WARNING")
            self.refresh_materials(None)

    ## \brief Show the optical functions of the model in their tab.
    #
    #  \param sconf: `dict` The scatterer configuration of the last build of
    #  the model as it is (None if it is out of date or failed): the plot
    #  shows the values that it uses.
    def refresh_materials(self, sconf):
        if self.closed:
            return
        self.materials_panel.show_model(gc.complete_config(self.model), self.base_folder(), sconf)

    ## \brief Build the model for the view in a worker thread.
    #
    #  \param force: `bool` Whether the Update button asked for it (a new
    #  build even if the model did not change).
    def start_update(self, force=False):
        if self.closed:
            return
        if force:
            self.update_generation += 1
        if self.update_thread is not None and self.update_thread.is_alive():
            self.update_pending = True
            return
        problems = list(self.invalid.values()) + list(self.invalid_rows.values())
        if problems:
            self.view_panel.set_status("Not updated: " + problems[0], "ERROR")
            return
        if not self.confirm_compact(ask_again=force):
            self.view_panel.set_status("Not updated: the large COMPACT lattice was not confirmed (Update asks again).",
                                       "WARNING")
            return
        generation = self.update_generation
        model = gc.complete_config(self.model)
        base = self.base_folder()
        ## \brief Work of the worker thread.
        def work():
            self.update_result = (generation, gv.build_view(model, base))
        self.update_result = None
        self.update_pending = False
        self.update_thread = threading.Thread(target=work, daemon=True)
        self.view_panel.set_status("Updating the view...")
        self.update_thread.start()
        self.poll_timer.start()

    ## \brief Show the result of the worker thread when it is ready.
    def poll_update(self):
        if self.update_thread is not None and self.update_thread.is_alive():
            return
        self.poll_timer.stop()
        self.update_thread = None
        if self.update_result is not None:
            generation, result = self.update_result
            self.update_result = None
            if generation == self.update_generation and not self.closed:
                self.show_update(result)
            else:
                self.update_pending = True
        if self.update_pending:
            self.update_pending = False
            self.start_update()

    ## \brief Show a built model, or why it could not be built.
    #
    #  \param result: `dict` The result of `nptm_gui_view.build_view()`.
    def show_update(self, result):
        self.refresh_materials(result['sconf'])
        if result['error'] is not None:
            self.view_panel.set_status("Not updated: " + result['error'], "ERROR")
            return
        self.view_panel.show_model(result, gc.type_rows(self.model))
        random_particle = gc.is_random(self.model) or len(
            gc.get_setting(self.model, 'particle_settings', 'sph_types', []) or []) == 0
        self.generated = result['generated'] if random_particle else None
        self.overlapping = set()
        self.protruding = set()
        for i, j, overlap in result['overlaps']['pairs']:
            self.overlapping.update((i, j))
        for i, excess in result['protrusions']['spheres']:
            self.protruding.add(i)
        self.refresh_spheres()
        errors = []
        pairs = len(result['overlaps']['pairs'])
        if pairs:
            errors.append("%d pair%s of spheres overlap by more than the tolerance: np_cluster and "
                          "np_inclusion would stop."%(pairs, "s" if pairs > 1 else ""))
        outside = len(result['protrusions']['spheres'])
        if outside:
            errors.append("%d sphere%s protrude%s from the external coating, which must include all the "
                          "spheres."%(outside, "s" if outside > 1 else "", "" if outside > 1 else "s"))
        if errors:
            self.view_panel.set_status("Not valid: " + " ".join(errors) + " See the Spheres page; the input "
                                       "files cannot be written.", "ERROR")
            return
        warnings = [text for level, text in result['messages'] if level == "WARNING"]
        if warnings:
            self.view_panel.set_status("Up to date. " + " ".join(warnings), "WARNING")
        else:
            self.view_panel.set_status("Up to date.")

    ## \brief Build the model and write its input files.
    #
    #  A new model is saved first, because the paths of the input files
    #  are relative to the folder of the YAML file.
    def write_files(self):
        if self.path is None:
            self.log("INFO", "save the configuration first: the input files are written next to it.")
            if not self.save_as():
                return
        sconf, gconf = self.build()
        if sconf is None:
            return
        if not self.geometry_ok:
            self.log("ERROR", "the particle cannot be computed (see the errors above): the input files were not "
                     "written.")
            return
        with gc.in_folder(self.base_folder()):
            missing = gc.missing_folders(sconf, gconf)
            if missing:
                buttons = QtWidgets.QMessageBox.StandardButton
                answer = QtWidgets.QMessageBox.question(
                    self, "Write input files",
                    "Create the folder %s?"%", ".join(os.path.abspath(f) for f in missing),
                    buttons.Yes | buttons.Cancel)
                if answer != buttons.Yes:
                    return
                try:
                    for folder in missing:
                        os.makedirs(folder)
                except OSError as ex:
                    self.log("ERROR", str(ex))
                    return
            result = nptm_model.write_legacy_sconf(sconf)
            if result == 0:
                result = nptm_model.write_legacy_gconf(gconf)
            if result != 0:
                self.log("ERROR", "could not write the input files.")
                return
            written = [os.path.abspath(str(conf['out_file'])) for conf in (sconf, gconf)]
            if nptm_model.wants_3d(self.model):
                if nptm_model.pyvista_available():
                    max_rad = gconf['max_rad']
                    if max_rad == 0.0:
                        max_rad = 20.0 * max(sconf['ros'])
                    nptm_model.write_obj(sconf, gconf, max_rad)
                    written.append(os.path.abspath(str(gconf['out_file'])) + ".obj")
                else:
                    self.log("WARNING", "3D export requested, but pyvista is not installed.")
        for path in written:
            self.log("INFO", "written %s."%path)

    # ----- messages -----

    ## \brief Add a message to the log.
    #
    #  \param level: `str` INFO, WARNING or ERROR.
    #  \param text: `str` The message.
    def log(self, level, text):
        self.log_view.appendPlainText("%s: %s"%(level, text))
        if level in ("WARNING", "ERROR"):
            self.statusBar().showMessage("%s: %s"%(level, text), 8000)

    ## \brief Show the version and the libraries.
    def about(self):
        QtWidgets.QMessageBox.about(
            self, "NP_TMcode model builder",
            "NP_TMcode model builder v%s\n\nBuilds the models of np_sphere, np_cluster and "
            "np_inclusion from the YAML configurations of model_maker.py.\n\n"
            "3D export: %s."%(__version__, "available" if nptm_model.pyvista_available() else "pyvista not installed"))

    ## \brief Ask about unsaved changes before closing.
    #
    #  \param event: `QCloseEvent` The event.
    def closeEvent(self, event):
        if self.confirm_discard():
            self.view_panel.close_view()
            event.accept()
        else:
            event.ignore()

## \brief Print a command-line help summary.
def print_help():
    print("NP_TMcode model builder: graphical tool to build model input files.")
    print("")
    print("Usage: \"./model_builder.py [CONFIG] [OPTIONS]\"")
    print("")
    print("CONFIG is a YAML configuration of model_maker.py to open (optional).")
    print("")
    print("Valid options are:")
    print("--help                Print this help and exit.")
    print("--version             Print script version and exit.")

## \brief Main execution code.
#
#  \param args: `list(str)` The command line arguments (without the script).
#  \return result: `int` Exit code (0 success, 1 PySide6 missing, 2 usage).
def main(args):
    path = None
    for arg in args:
        if arg.startswith("--help"):
            print_help()
            return 0
        elif arg.startswith("--version"):
            print("model_builder.py v%s."%__version__)
            return 0
        elif arg.startswith("-") or path is not None:
            print("ERROR: unrecognized argument \"%s\" (see --help)."%arg)
            return 2
        else:
            path = arg
    if not HAVE_QT:
        print("ERROR: the model builder needs PySide6 (for instance: pip install PySide6).")
        print("INFO: model_maker.py builds the models from the command line.")
        return 1
    app = QtWidgets.QApplication(sys.argv[:1])
    app.setApplicationName("NP_TMcode model builder")
    window = MainWindow(path)
    window.show()
    return app.exec()

## \cond
if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
## \endcond
