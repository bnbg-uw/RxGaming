"""
    Copyright (C) 2024  University of Washington
    This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details.
You should have received a copy of the GNU General Public License along with this program.  If not, see https://www.gnu.org/licenses/.

Bryce Bartl-Geller
University of Washington Forest Resilience Lab
12/6/2024

projectsettingsactivity.py
Handles user input and hands it off to ``ProjectSettings`` for processing.
"""

from __future__ import annotations

from pathlib import Path
import traceback
from typing import Any

from PySide6.QtCore import QTimer, Slot
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QFormLayout,
    QHBoxLayout,
    QInputDialog,
    QLineEdit,
    QMessageBox,
    QPushButton,
    QSpinBox,
    QTextBrowser,
    QVBoxLayout,
)

from activity import Activity, SavedState, WindowMode
from gaming_ui.state import StandViewState
from gamingactivity import GamingActivity
from persistence import build_form_state, project_root_has_existing_save, write_project_settings_file, write_project_snapshot
from rxgaming_core import (
    ProjectArea,
    ProjectSettings,
    cancel_project_area_build,
    finish_project_area_build,
    inspect_lidar_source,
    poll_project_area_build,
    start_project_area_build,
    validate_raw_lidar_project_folder,
)
from widgets import QFileSelectionLineEdit

PROGRESS_POLL_INTERVAL_MS = 100
VERTICAL_UNITS = (("Metres", "m"), ("International feet", "ft"), ("US survey feet", "us-ft"))


class ProjectSettingsActivity(Activity):
    """Collect project inputs and build the native project area in the background."""

    def on_start(self, saved_state: SavedState, **kwargs: Any) -> None:
        self.save_file_location = ""
        self.prop_table_path = kwargs["prop_table_path"]
        self.fia_path = kwargs["fia_path"]
        self.worker = None
        self._closed = False
        self._raw_lidar_selected = False
        self._last_progress_line = ""
        self._progress_timer = QTimer(self.window)
        self._progress_timer.setInterval(PROGRESS_POLL_INTERVAL_MS)
        self._progress_timer.timeout.connect(self._poll_worker_progress)

        assert isinstance(self.prop_table_path, str)
        assert isinstance(self.fia_path, str)

        self.prj_name_edit = QLineEdit()
        self.unit_poly_path_edit = QFileSelectionLineEdit(filter="ESRI Shapefile (*.shp)")
        self.reference_data_path_edit = QFileSelectionLineEdit(filter="Comma-separated values (*.csv)")
        self.lidar_data_path_edit = QFileSelectionLineEdit(
            caption="Choose lidar data",
            file_type=QFileSelectionLineEdit.FileType.FileOrDirectory,
            filter="LAS/LAZ point clouds (*.las *.laz *.LAS *.LAZ)",
        )
        self.lidar_vertical_units_edit = QComboBox()
        self.lidar_vertical_units_edit.addItem("Auto (embedded units)", "")
        for label, value in VERTICAL_UNITS:
            self.lidar_vertical_units_edit.addItem(label, value)
        self.lidar_vertical_units_edit.setToolTip("Used for point clouds without embedded vertical units.")
        self.lidar_dem_path_edit = QFileSelectionLineEdit(caption="Choose a ground elevation raster")
        self.lidar_dem_path_edit.line_edit.setPlaceholderText("Derive terrain from ground points")
        self.unit_name_edit = QLineEdit()
        self.threads_edit = QSpinBox()
        self.threads_edit.setMinimum(1)
        self.auto_save_checkbox = QCheckBox()
        self.auto_save_line_edit = QFileSelectionLineEdit(
            caption="Choose project folder...",
            file_type=QFileSelectionLineEdit.FileType.Directory,
        )
        self.auto_save_line_edit.setEnabled(False)

        form_layout = QFormLayout()
        form_layout.addRow("Project name", self.prj_name_edit)
        form_layout.addRow("Treatment unit polygon shapefile", self.unit_poly_path_edit)
        form_layout.addRow("Lidar data file or folder", self.lidar_data_path_edit)
        form_layout.addRow("Vertical units (optional)", self.lidar_vertical_units_edit)
        form_layout.addRow("Ground DEM (optional)", self.lidar_dem_path_edit)
        self._form_layout = form_layout
        self._show_raw_lidar_options(False)
        form_layout.addRow("Reference data table (optional)", self.reference_data_path_edit)
        form_layout.addRow("Unit name field (optional)", self.unit_name_edit)
        form_layout.addRow("Number of threads to process on:", self.threads_edit)
        form_layout.addRow("Auto-Save?", self.auto_save_checkbox)
        form_layout.addRow("Project Folder", self.auto_save_line_edit)

        self.start_button = QPushButton("Start")
        self.save_button = QPushButton("Save settings")
        self.save_as_button = QPushButton("Save settings as")

        button_layout = QHBoxLayout()
        button_layout.addWidget(self.start_button)
        button_layout.addWidget(self.save_button)
        button_layout.addWidget(self.save_as_button)

        outer_layout = QVBoxLayout()
        outer_layout.addLayout(form_layout)
        outer_layout.addLayout(button_layout)

        self.text_output = QTextBrowser()
        outer_layout.addWidget(self.text_output)

        self.window.setLayout(outer_layout)
        self.window.setWindowTitle("Project settings. Rxgaming tool version: {0}".format(Activity.version))

        self.auto_save_checkbox.stateChanged.connect(self.save_changed)
        self.start_button.clicked.connect(self.start_clicked)
        self.save_button.clicked.connect(self.save_clicked)
        self.save_as_button.clicked.connect(self.save_as_clicked)
        self._lidar_source_timer = QTimer(self.window)
        self._lidar_source_timer.setSingleShot(True)
        self._lidar_source_timer.setInterval(250)
        self._lidar_source_timer.timeout.connect(self._refresh_lidar_source)
        self.lidar_data_path_edit.line_edit.textChanged.connect(lambda: self._lidar_source_timer.start())
        self.lidar_data_path_edit.line_edit.editingFinished.connect(self._refresh_lidar_source)

        form_state = saved_state.get("ProjectSettingsForm")
        if isinstance(form_state, dict):
            self._apply_form_state(form_state)
        value = saved_state.get("save_file_location")
        if value is not None:
            self.save_file_location = value

    def save(self) -> SavedState:
        return {
            "ProjectSettingsForm": self._collect_form_state(),
            "save_file_location": self.save_file_location,
        }

    def start_clicked(self, checked: bool = False) -> None:
        del checked

        auto_save_text = self.auto_save_line_edit.text().strip()
        unit_poly_path = Path(self.unit_poly_path_edit.text())
        lidar_text = self.lidar_data_path_edit.text().strip()
        lidar_data_path = Path(lidar_text)
        reference_text = self.reference_data_path_edit.text()
        reference_data_path = Path(reference_text) if reference_text else None

        if not unit_poly_path.exists():
            self.notify_exception("The unit polygon file path does not exist. Enter a valid file path before continuing.")
            return
        if unit_poly_path.suffix.lower() != ".shp":
            self.notify_exception("The unit polygon expected file type is shapefile. Enter a valid file before continuing.")
            return

        if not lidar_text or not lidar_data_path.exists():
            self.notify_exception("The lidar dataset path provided does not exist. Enter a valid file path before continuing.")
            return
        if reference_data_path is not None and reference_data_path.suffix.lower() != ".csv":
            self.notify_exception("The reference dataset expected file type is csv. Enter a valid csv before continuing.")
            return

        try:
            vertical_units = self.lidar_vertical_units_edit.currentData()
            source, missing_units_file = inspect_lidar_source(str(lidar_data_path), not vertical_units)
            self._show_raw_lidar_options(source == "raw")
            if not source:
                raise ValueError("Choose a processed lidar folder, a LAS/LAZ file, or a folder of LAS/LAZ tiles.")
            auto_save_path = None
            if source == "raw" or self.auto_save_checkbox.isChecked():
                if not auto_save_text:
                    if source == "raw":
                        raise ValueError("Choose an Auto-Save project folder for raw LAS/LAZ imports.")
                    raise ValueError("Enter a project folder path before enabling Auto-Save.")
                auto_save_path = Path(auto_save_text)
                if not auto_save_path.parent.exists():
                    raise ValueError("The parent folder for the project folder does not exist. Enter a valid folder path before continuing.")
            dem_path = ""
            if source == "raw":
                validate_raw_lidar_project_folder(str(auto_save_path))
                auto_save_path = auto_save_path.resolve()
                dem_path = self.lidar_dem_path_edit.text().strip()
                if dem_path and not Path(dem_path).is_file():
                    raise ValueError("The ground DEM must be an existing raster file.")
                if missing_units_file:
                    selected, accepted = QInputDialog.getItem(
                        self.window, "Vertical units",
                        f"{Path(missing_units_file).name} has no embedded vertical units. Choose the units for files that omit them.",
                        [label for label, _ in VERTICAL_UNITS], 0, False,
                    )
                    if not accepted:
                        return
                    vertical_units = dict(VERTICAL_UNITS)[selected]
                    self.lidar_vertical_units_edit.setCurrentIndex(self.lidar_vertical_units_edit.findData(vertical_units))
            else:
                vertical_units = ""
        except (OSError, RuntimeError, ValueError) as exc:
            self.notify_exception(str(exc))
            return

        if auto_save_path is not None and project_root_has_existing_save(auto_save_path):
            answer = QMessageBox.question(
                self.window,
                "Overwrite existing save?",
                f"This folder already contains saved RxGaming files.\n\n{auto_save_path}\n\n"
                "Use this Auto-Save folder and allow existing project or settings files to be overwritten?",
                QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No,
                QMessageBox.StandardButton.No,
            )
            if answer != QMessageBox.StandardButton.Yes:
                return

        self.text_output.clear()
        self._append_progress("Processing started:")
        self.start_button.setEnabled(False)
        self._last_progress_line = ""

        self.worker = ProjectBuildWorker(
            self.prj_name_edit.text(),
            str(unit_poly_path),
            str(reference_data_path) if reference_data_path is not None else "",
            self.prop_table_path,
            self.fia_path,
            str(lidar_data_path),
            self.unit_name_edit.text(),
            str(auto_save_path) if auto_save_path is not None else "",
            self.threads_edit.value(),
            vertical_units,
            dem_path,
            raw_lidar=source == "raw",
            form_state=self._collect_form_state(),
        )
        try:
            self.worker.start()
        except Exception as exc:
            self.start_button.setEnabled(True)
            message = "{0}\n\nDebugging Traceback:\n{1}".format(exc, traceback.format_exc())
            self.notify_exception(message)
            self.worker = None
            return
        self._progress_timer.start()

    def start_gamingactivity(self, result: Any, auto_save_path: str, *, raw_lidar: bool = False) -> None:
        if not isinstance(result, dict):
            self.notify_exception(str(result))
            return

        project_settings = result.get("project_settings")
        project_area = result.get("project_area")
        if not isinstance(project_settings, ProjectSettings) or not isinstance(project_area, ProjectArea):
            self.notify_exception("Project build did not return a valid ProjectSettings and ProjectArea.")
            return

        try:
            form_state = result.get("form_state") or self._collect_form_state()
            form_state["auto_save_enabled"] = bool(auto_save_path)
            if auto_save_path:
                form_state["auto_save_path"] = auto_save_path
            session_state = {}
            if raw_lidar:
                validate_raw_lidar_project_folder(auto_save_path)
                initial_state = StandViewState().to_dict()
                write_project_snapshot(
                    auto_save_path,
                    app_version=Activity.version,
                    project_settings=project_settings,
                    project_area=project_area,
                    session_state=initial_state,
                    form_state=form_state,
                )
                session_state = initial_state
            Activity.start_activity(
                GamingActivity,
                None,
                {
                    "ProjectSettings": project_settings,
                    "ProjectArea": project_area,
                    "ProjectSettingsForm": form_state,
                    "ProjectSnapshotPath": auto_save_path or None,
                    "SessionState": session_state,
                },
                WindowMode.Sibling,
            )
            self.stop()
        except Exception as exc:
            message = "{0}\n\nDebugging Traceback:\n{1}".format(exc, traceback.format_exc())
            self.notify_exception(message)

    def save_changed(self, state: int) -> None:
        self.auto_save_line_edit.setEnabled(self._raw_lidar_selected or bool(state))

    def save_clicked(self, checked: bool = False) -> None:
        del checked
        if self.save_file_location:
            save_path = Path(self.save_file_location)
            if save_path.parent.exists():
                write_project_settings_file(save_path, self._collect_form_state(), app_version=Activity.version)
                self.notify_save_success("Settings file saved successfully.")
                return
        self.save_as_clicked()

    def save_as_clicked(self, checked: bool = False) -> None:
        del checked
        from PySide6.QtWidgets import QFileDialog

        selected_path = QFileDialog.getSaveFileName(
            self.window,
            "Save settings file as...",
            str(self._default_settings_path()),
            "RxGaming settings files (*.json)",
        )[0]
        if selected_path == "":
            return

        save_path = Path(selected_path)
        write_project_settings_file(save_path, self._collect_form_state(), app_version=Activity.version)
        self.save_file_location = str(save_path)
        self.notify_save_success("Settings file saved successfully.")

    @Slot(str)
    def _append_progress(self, text: str) -> None:
        if not text or self._closed:
            return
        if self.text_output.toPlainText():
            self.text_output.insertPlainText("\n")
        self.text_output.insertPlainText(text)
        self.text_output.ensureCursorVisible()

    @Slot()
    def _poll_worker_progress(self) -> None:
        if self._closed or self.worker is None:
            return
        try:
            snapshot = self.worker.poll_snapshot()
        except Exception as exc:
            self._stop_progress_timer()
            self.start_button.setEnabled(True)
            self._dispose_worker()
            self.notify_exception("{0}\n\nDebugging Traceback:\n{1}".format(exc, traceback.format_exc()))
            return

        rendered_line = self._render_progress_snapshot(snapshot)
        if rendered_line and rendered_line != self._last_progress_line:
            self._append_progress(rendered_line)
            self._last_progress_line = rendered_line

        status = str(getattr(snapshot, "status", ""))
        if status not in {"succeeded", "failed"}:
            return

        self._stop_progress_timer()
        worker = self.worker
        assert worker is not None
        try:
            project_area = worker.finalize()
            project_settings = worker.project_settings
            if project_settings is None or not isinstance(project_area, ProjectArea):
                raise TypeError("Project build did not return a valid ProjectSettings and ProjectArea.")
        except Exception as exc:
            self.start_button.setEnabled(True)
            self._dispose_worker()
            self.notify_exception("{0}\n\nDebugging Traceback:\n{1}".format(exc, traceback.format_exc()))
            return

        self.start_button.setEnabled(True)
        self._append_progress("Project area ready.")
        result = {
            "project_settings": project_settings,
            "project_area": project_area,
            "form_state": worker.form_state,
        }
        self._dispose_worker()
        self.start_gamingactivity(result, worker.save_path, raw_lidar=worker.raw_lidar)

    def _render_progress_snapshot(self, snapshot: Any) -> str:
        message = str(getattr(snapshot, "message", "") or getattr(snapshot, "error", ""))
        completed = getattr(snapshot, "completed", -1)
        total = getattr(snapshot, "total", -1)

        if isinstance(completed, int) and isinstance(total, int) and total > 0 and completed >= 0:
            suffix = f"[{completed}/{total}]"
            if message:
                if suffix not in message:
                    return f"{message} {suffix}"
                return message
            return f"Progress {suffix}"

        return message

    def _stop_progress_timer(self) -> None:
        if self._progress_timer.isActive():
            self._progress_timer.stop()

    def _dispose_worker(self) -> None:
        worker = self.worker
        self.worker = None
        if worker is not None:
            worker.dispose()

    def _on_window_close(self, window: Any) -> None:
        self._closed = True
        self._lidar_source_timer.stop()
        self._stop_progress_timer()
        self._dispose_worker()
        super()._on_window_close(window)

    @staticmethod
    def notify_save_success(text: str) -> None:
        msg = QMessageBox()
        msg.setIcon(QMessageBox.Icon.Information)
        msg.setText(text)
        msg.setWindowTitle("Result")
        msg.setStandardButtons(QMessageBox.StandardButton.Ok)
        msg.exec()

    @staticmethod
    def notify_exception(text: str) -> None:
        msg = QMessageBox()
        msg.setIcon(QMessageBox.Icon.Warning)
        msg.setText(
            "There were errors with some of the parameters provided.\n"
            "Often a description of the error is provided below, "
            "with further in depth traceback reporting after. "
            "If you would like to report this error or believe you have encountered a bug, "
            "Please email this text to bnbg@uw.edu. Thank you:"
        )
        msg.setInformativeText(text)
        msg.setWindowTitle("Parameter error")
        msg.setStandardButtons(QMessageBox.StandardButton.Ok)
        msg.exec()

    def _collect_form_state(self) -> dict[str, Any]:
        return build_form_state(
            project_name=self.prj_name_edit.text(),
            unit_poly_path=self.unit_poly_path_edit.text(),
            reference_data_path=self.reference_data_path_edit.text(),
            lidar_data_path=self.lidar_data_path_edit.text(),
            lidar_vertical_units=self.lidar_vertical_units_edit.currentData(),
            lidar_dem_path=self.lidar_dem_path_edit.text(),
            unit_name=self.unit_name_edit.text(),
            threads=self.threads_edit.value(),
            auto_save_enabled=self._raw_lidar_selected or self.auto_save_checkbox.isChecked(),
            auto_save_path=self.auto_save_line_edit.text(),
        )

    def _apply_form_state(self, form_state: dict[str, Any]) -> None:
        self.prj_name_edit.setText(str(form_state.get("project_name", "")))
        self.unit_poly_path_edit.set_text(str(form_state.get("unit_poly_path", "")))
        self.reference_data_path_edit.set_text(str(form_state.get("reference_data_path", "")))
        self.lidar_data_path_edit.set_text(str(form_state.get("lidar_data_path", "")))
        units = self.lidar_vertical_units_edit.findData(form_state.get("lidar_vertical_units", ""))
        self.lidar_vertical_units_edit.setCurrentIndex(max(0, units))
        self.lidar_dem_path_edit.set_text(str(form_state.get("lidar_dem_path", "")))
        self._refresh_lidar_source()
        self.unit_name_edit.setText(str(form_state.get("unit_name", "")))
        self.threads_edit.setValue(int(form_state.get("threads", 1)))
        self.auto_save_checkbox.setChecked(bool(form_state.get("auto_save_enabled", False)))
        self.auto_save_line_edit.set_text(str(form_state.get("auto_save_path", "")))

    def _show_raw_lidar_options(self, visible: bool) -> None:
        self._raw_lidar_selected = visible
        for field in (self.lidar_vertical_units_edit, self.lidar_dem_path_edit):
            self._form_layout.setRowVisible(field, visible)
        self._form_layout.setRowVisible(self.auto_save_checkbox, not visible)
        self.auto_save_line_edit.setEnabled(visible or self.auto_save_checkbox.isChecked())
        self.auto_save_line_edit.setToolTip(
            "Raw LAS/LAZ imports require a project folder outside the Windows system drive. Large imports use it for scratch files."
            if visible else ""
        )

    def _refresh_lidar_source(self) -> None:
        self._lidar_source_timer.stop()
        path = self.lidar_data_path_edit.text().strip()
        try:
            source, _ = inspect_lidar_source(path) if path else ("", "")
        except (OSError, RuntimeError, ValueError):
            source = ""
        self._show_raw_lidar_options(source == "raw")

    def _default_settings_path(self) -> Path:
        if self.save_file_location:
            return Path(self.save_file_location)
        return Path.cwd() / "settings.json"


class ProjectBuildWorker:
    def __init__(
        self,
        prj_name: str,
        unit: str,
        ref: str,
        prop_table: str,
        fia: str,
        lidar: str,
        unit_name: str,
        save_path: str,
        threads: int,
        lidar_vertical_units: str = "",
        lidar_dem_path: str = "",
        *,
        raw_lidar: bool = False,
        form_state: dict[str, Any] | None = None,
    ):
        self.prj_name = prj_name
        self.unit = unit
        self.ref = ref
        self.prop_table = prop_table
        self.fia = fia
        self.lidar = lidar
        self.unit_name = unit_name
        self.save_path = save_path
        self.threads = threads
        self.lidar_vertical_units = lidar_vertical_units
        self.lidar_dem_path = lidar_dem_path
        self.raw_lidar = raw_lidar
        self.form_state = form_state
        self.handle = None
        self.project_settings: ProjectSettings | None = None

    def start(self) -> None:
        self.project_settings = ProjectSettings(
            self.prj_name,
            self.unit,
            self.ref,
            self.prop_table,
            self.fia,
            self.lidar,
            self.unit_name,
            self.save_path,
            self.threads,
            self.lidar_vertical_units,
            self.lidar_dem_path,
        )
        self.handle = start_project_area_build(self.project_settings)

    def poll_snapshot(self) -> Any:
        if self.handle is None:
            raise RuntimeError("No project build is currently running.")
        return poll_project_area_build(self.handle)

    def finalize(self) -> ProjectArea:
        if self.handle is None:
            raise RuntimeError("No project build is currently running.")
        return finish_project_area_build(self.handle)

    def dispose(self) -> None:
        if self.handle is not None:
            handle, self.handle = self.handle, None
            cancel_project_area_build(handle)
