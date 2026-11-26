#!/usr/bin/env python3

import os
import sys
import subprocess
import hashlib
import json
import re
import math
import threading
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path
from PySide6.QtCore import Qt, QThread, Signal, QTimer, QAbstractTableModel, QModelIndex, QSortFilterProxyModel, QRectF
from PySide6.QtGui import QPixmap, QFont, QIcon, QIntValidator, QColor, QPainter, QTextCursor
from PySide6.QtWidgets import (
    QApplication, QWidget, QLabel, QPushButton, QLineEdit, QTextEdit,
    QTextBrowser, QDialog, QFileDialog, QMessageBox, QGridLayout,
    QVBoxLayout, QHBoxLayout, QFrame, QSizePolicy, QCheckBox,
    QSplitter, QScrollArea, QTableView, QStyledItemDelegate, QHeaderView, QStyle, QTabWidget, QInputDialog
)
from licensing import (
    CAP_ADVANCED_SETTINGS,
    CAP_CSV_EXPORT,
    CAP_DEMUX_EXPORT,
    CAP_FULL_INDEX_DETECTION,
    CAP_ETA_REGEX,
    CAP_UNEXPECTED_INDEX_DETECTION,
    create_activation_request,
    format_machine_id,
    get_license_context,
    get_machine_id,
    install_license,
    verify_installed_license,
)


APP_VERSION = "1.0.0"
SEQME_GREEN = "#7DBA12"
SEQME_GREEN_DARK = "#6DA60F"
DARK = "#231F20"
TEXT = "#333333"
MUTED = "#777777"
BG = "#F4F6F4"
CARD = "#FFFFFF"
BORDER = "#DDE3DD"
CONSOLE_BG = "#151515"
CONSOLE_FG = "#EDEDED"

EULA_FILENAME = "EULA.txt"
EULA_ACCEPTANCE_VERSION = "2026-09-01"
MANUAL_FILENAME = "manual.html"

CONSUMER_CONSENT_TEXT = (
    "I expressly request that SEQme s.r.o. begin supplying the digital content "
    "before expiry of the statutory withdrawal period. I acknowledge that, once "
    "the supply of the digital content has begun, I lose my statutory right to "
    "withdraw from the contract to the extent provided by applicable mandatory law."
)


def get_app_dir():
    if getattr(sys, "frozen", False):
        return Path(sys.executable).resolve().parent
    return Path(__file__).resolve().parent


def resource_path(filename):
    if getattr(sys, "frozen", False):
        base = Path(getattr(sys, "_MEIPASS", Path(sys.executable).resolve().parent))
    else:
        base = Path(__file__).resolve().parent

    p1 = base / filename
    if p1.exists():
        return p1

    p2 = Path(sys.executable).resolve().parent / filename
    if p2.exists():
        return p2

    return p1


def get_eula_path():
    bundled = resource_path(EULA_FILENAME)
    if bundled.exists():
        return bundled

    external = get_app_dir() / EULA_FILENAME
    if external.exists():
        return external

    return bundled


def get_eula_acceptance_path():
    if os.name == "nt":
        base = Path(os.environ.get("APPDATA", Path.home() / "AppData" / "Roaming"))
    else:
        base = Path(os.environ.get("XDG_CONFIG_HOME", Path.home() / ".config"))

    return base / "SEQme" / "ONT_Pooling_Monitor" / "eula_acceptance.json"


def read_manual_html():
    manual_path = resource_path(MANUAL_FILENAME)
    if not manual_path.is_file():
        raise FileNotFoundError(f"Cannot find {MANUAL_FILENAME}: {manual_path}")
    return manual_path.read_text(encoding="utf-8"), manual_path


def read_eula():
    eula_path = get_eula_path()
    if not eula_path.exists():
        raise FileNotFoundError(f"Cannot find {EULA_FILENAME}: {eula_path}")

    text = eula_path.read_text(encoding="utf-8")
    digest = hashlib.sha256(text.encode("utf-8")).hexdigest()
    return text, digest, eula_path


def has_current_eula_acceptance(eula_hash):
    path = get_eula_acceptance_path()
    if not path.exists():
        return False

    try:
        record = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError, TypeError):
        return False

    return (
        record.get("eula_version") == EULA_ACCEPTANCE_VERSION
        and record.get("eula_sha256") == eula_hash
        and record.get("eula_accepted") is True
        and record.get("consumer_consent") is True
    )


def save_eula_acceptance(eula_hash):
    path = get_eula_acceptance_path()
    path.parent.mkdir(parents=True, exist_ok=True)

    record = {
        "eula_version": EULA_ACCEPTANCE_VERSION,
        "eula_sha256": eula_hash,
        "eula_accepted": True,
        "consumer_consent": True,
        "accepted_at_utc": datetime.now(timezone.utc).isoformat(),
    }

    temp_path = path.with_suffix(".tmp")
    temp_path.write_text(json.dumps(record, indent=2), encoding="utf-8")
    temp_path.replace(path)


def get_backend_binary():
    backend_dir = get_app_dir() / "pooling_monitor.dist"

    if os.name == "nt":
        candidates = [backend_dir / "pooling_monitor.exe"]
    else:
        candidates = [
            backend_dir / "pooling_monitor",
            backend_dir / "pooling_monitor.bin",
        ]

    for candidate in candidates:
        if candidate.is_file():
            return candidate

    return candidates[0]


class EulaDialog(QDialog):
    def __init__(self, eula_text, eula_hash, parent=None):
        super().__init__(parent)
        self.eula_hash = eula_hash
        self.accepted_successfully = False

        self.setWindowTitle("ONT Pooling Monitor — Licence Agreement")
        self.resize(1100, 900)
        self.setMinimumSize(940, 650)
        self.setModal(True)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(22, 22, 22, 22)
        layout.setSpacing(14)

        title = QLabel("End User Licence Agreement")
        title.setObjectName("eulaTitle")

        instruction = QLabel(
            "Please read the agreement. To continue, accept the EULA and provide "
            "the separate consumer consent below."
        )
        instruction.setWordWrap(True)
        instruction.setObjectName("eulaInstruction")

        browser = QTextBrowser()
        browser.setPlainText(eula_text)
        browser.setObjectName("eulaBrowser")

        self.eula_checkbox = QCheckBox(
            "I have read and agree to the End User Licence Agreement."
        )
        self.eula_checkbox.setObjectName("eulaCheckbox")

        consent_heading = QLabel("Consumer consent to immediate supply of digital content")
        consent_heading.setObjectName("consentHeading")
        consent_heading.setWordWrap(True)

        self.consumer_checkbox = QCheckBox()
        self.consumer_checkbox.setObjectName("consumerCheckbox")

        consumer_text = QLabel(CONSUMER_CONSENT_TEXT)
        consumer_text.setObjectName("consumerConsentText")
        consumer_text.setWordWrap(True)

        consumer_row = QHBoxLayout()
        consumer_row.setSpacing(10)
        consumer_row.setContentsMargins(12, 10, 12, 10)
        consumer_row.addWidget(self.consumer_checkbox, 0, Qt.AlignTop)
        consumer_row.addWidget(consumer_text, 1)

        consumer_frame = QFrame()
        consumer_frame.setObjectName("consumerFrame")
        consumer_frame.setLayout(consumer_row)

        rights_note = QLabel(
            "This consent does not affect any other statutory consumer rights that "
            "cannot lawfully be excluded or restricted."
        )
        rights_note.setObjectName("rightsNote")
        rights_note.setWordWrap(True)

        button_row = QHBoxLayout()
        button_row.addStretch()

        decline_button = QPushButton("Decline")
        decline_button.setObjectName("declineButton")
        decline_button.clicked.connect(self.reject)

        self.accept_button = QPushButton("Agree and continue")
        self.accept_button.setObjectName("acceptButton")
        self.accept_button.setEnabled(False)
        self.accept_button.clicked.connect(self.accept_agreement)

        button_row.addWidget(decline_button)
        button_row.addWidget(self.accept_button)

        layout.addWidget(title)
        layout.addWidget(instruction)
        layout.addWidget(browser, stretch=1)
        layout.addWidget(self.eula_checkbox)
        layout.addWidget(consent_heading)
        layout.addWidget(consumer_frame)
        layout.addWidget(rights_note)
        layout.addLayout(button_row)

        self.eula_checkbox.toggled.connect(self.update_accept_button)
        self.consumer_checkbox.toggled.connect(self.update_accept_button)

        self.setStyleSheet(f"""
            QDialog {{ background: {BG}; }}
            QLabel {{ background: transparent; }}
            QCheckBox {{ color: {TEXT}; background: transparent; }}
            #eulaTitle {{ color: {DARK}; font-size: 24px; font-weight: 700; }}
            #eulaInstruction, #rightsNote {{ color: {MUTED}; font-size: 13px; }}
            QTextBrowser#eulaBrowser {{
                background: white; color: {TEXT}; border: 1px solid {BORDER};
                border-radius: 12px; padding: 14px; font-size: 13px;
            }}
            #eulaCheckbox {{ color: {TEXT}; background: transparent; font-weight: 600; spacing: 10px; }}
            QCheckBox::indicator {{ width: 16px; height: 16px; background: white; border: 2px solid black; border-radius: 2px; }}
            QCheckBox::indicator:checked {{ background: {SEQME_GREEN}; border: 2px solid black; }}
            #consumerCheckbox {{ color: {TEXT}; background: transparent; }}
            #consentHeading {{ color: {DARK}; font-size: 15px; font-weight: 700; margin-top: 4px; }}
            #consumerFrame {{ background: white; border: 1px solid {BORDER}; border-radius: 10px; }}
            #consumerConsentText {{ background: transparent; color: {TEXT}; font-size: 13px; }}
            QPushButton {{ border-radius: 10px; padding: 9px 18px; font-weight: 600; }}
            #acceptButton {{ background: {SEQME_GREEN}; color: white; }}
            #acceptButton:hover {{ background: {SEQME_GREEN_DARK}; }}
            #acceptButton:disabled {{ background: #B8C6B2; color: #F2F2F2; }}
            #declineButton {{ background: white; color: {DARK}; border: 1px solid #C9D2C9; }}
        """)

    def update_accept_button(self):
        self.accept_button.setEnabled(
            self.eula_checkbox.isChecked() and self.consumer_checkbox.isChecked()
        )

    def accept_agreement(self):
        try:
            save_eula_acceptance(self.eula_hash)
        except OSError as exc:
            QMessageBox.critical(
                self, "Cannot save acceptance", f"The acceptance record could not be saved:\n{exc}"
            )
            return

        self.accepted_successfully = True
        self.accept()


class LicenceDialog(QDialog):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.parent_gui = parent
        self.setWindowTitle("ONT Pooling Monitor — Licence")
        self.resize(680, 360)
        self.setModal(True)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(24, 24, 24, 24)
        layout.setSpacing(14)

        title = QLabel("Software licence")
        title.setObjectName("licenceTitle")
        layout.addWidget(title)

        self.status_label = QLabel()
        self.status_label.setWordWrap(True)
        layout.addWidget(self.status_label)

        machine_label = QLabel("Machine ID")
        machine_label.setObjectName("licenceHeading")
        layout.addWidget(machine_label)

        machine_row = QHBoxLayout()
        self.machine_id_edit = QLineEdit(format_machine_id())
        self.machine_id_edit.setReadOnly(True)
        copy_button = QPushButton("Copy")
        copy_button.clicked.connect(self.copy_machine_id)
        machine_row.addWidget(self.machine_id_edit, 1)
        machine_row.addWidget(copy_button)
        layout.addLayout(machine_row)

        explanation = QLabel(
            "For offline activation, save an activation request and send it to SEQme. "
            "After purchase you will receive a .seqmelic licence file for this computer."
        )
        explanation.setWordWrap(True)
        explanation.setObjectName("licenceHelp")
        layout.addWidget(explanation)

        buttons = QHBoxLayout()
        save_request = QPushButton("Save activation request")
        save_request.clicked.connect(self.save_activation_request)
        import_licence = QPushButton("Import licence")
        import_licence.setObjectName("primaryLicenceButton")
        import_licence.clicked.connect(self.import_licence)
        close_button = QPushButton("Close")
        close_button.clicked.connect(self.accept)

        buttons.addWidget(save_request)
        buttons.addWidget(import_licence)
        buttons.addStretch()
        buttons.addWidget(close_button)
        layout.addLayout(buttons)

        self.refresh_status()

        self.setStyleSheet(f"""
            QDialog {{ background: {BG}; color: {TEXT}; }}
            #licenceTitle {{ color: {DARK}; font-size: 23px; font-weight: 700; }}
            #licenceHeading {{ font-weight: 700; }}
            #licenceHelp {{ color: {MUTED}; }}
            QLineEdit {{ background: white; border: 1px solid #C9D2C9; border-radius: 8px; padding: 8px; }}
            QPushButton {{ border-radius: 9px; padding: 9px 14px; font-weight: 600; }}
            #primaryLicenceButton {{ background: {SEQME_GREEN}; color: white; }}
            #primaryLicenceButton:hover {{ background: {SEQME_GREEN_DARK}; }}
        """)

    def refresh_status(self):
        valid, payload, message = verify_installed_license()
        if valid:
            customer = payload.get("customer", "")
            expires = payload.get("expires_at_utc", "")
            self.status_label.setText(
                f"LICENSED\nLicensed to: {customer}\nValid until: {expires}"
            )
        else:
            self.status_label.setText(f"TRIAL / NOT LICENSED\n{message}")

    def copy_machine_id(self):
        QApplication.clipboard().setText(get_machine_id())
        QMessageBox.information(self, "Machine ID copied", "Machine ID copied to clipboard.")

    def save_activation_request(self):
        path, _ = QFileDialog.getSaveFileName(
            self,
            "Save activation request",
            "ONT-Pooling-Monitor.activation",
            "Activation request (*.activation)",
        )
        if not path:
            return
        if not path.lower().endswith(".activation"):
            path += ".activation"

        try:
            create_activation_request(path, APP_VERSION)
        except Exception as exc:
            QMessageBox.critical(self, "Cannot create activation request", str(exc))
            return

        QMessageBox.information(
            self,
            "Activation request created",
            "Activation request created successfully.\n\nSend this .activation file to SEQme when purchasing your licence.",
        )

    def import_licence(self):
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Import licence",
            "",
            "SEQme licence (*.seqmelic);;All files (*)",
        )
        if not path:
            return

        valid, payload, message = install_license(path)
        if not valid:
            QMessageBox.critical(self, "Invalid licence", message)
            return

        QMessageBox.information(
            self,
            "Licence activated",
            "Licence was installed successfully.\n\n"
            f"Licensed to: {payload.get('customer', '')}\n"
            f"Licence ID: {payload.get('license_id', '')}",
        )
        self.refresh_status()
        if self.parent_gui is not None:
            self.parent_gui.refresh_license_ui()


class Worker(QThread):
    output = Signal(str)
    finished_with_code = Signal(int)
    failed = Signal(str)

    def __init__(self, cmd, cwd):
        super().__init__()
        self.cmd, self.cwd = cmd, cwd
        self.stop_requested = threading.Event()
        self.forced = False
        self.lock = threading.Lock()
        self.process = None
        self.latest = None

    def take_report(self):
        with self.lock:
            report, self.latest = self.latest, None
        return report

    def stop(self):
        self.stop_requested.set()
        with self.lock:
            if self.process is not None and self.process.poll() is None:
                try:
                    self.process.stdin.write("STOP\n")
                    self.process.stdin.flush()
                except (OSError, ValueError):
                    pass

    def force_stop(self):
        with self.lock:
            if self.process is not None and self.process.poll() is None:
                self.forced = True
                try:
                    self.process.kill()
                except OSError:
                    pass

    def run(self):
        try:
            env = dict(os.environ, PYTHONUNBUFFERED="1")
            kwargs = dict(cwd=str(self.cwd), stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, text=True, bufsize=1,
                          encoding="utf-8", errors="replace", env=env)
            if os.name == "nt":
                kwargs["creationflags"] = subprocess.CREATE_NO_WINDOW
            with self.lock:
                self.process = subprocess.Popen(self.cmd + ["--gui-stop-pipe"], **kwargs)
            if self.stop_requested.is_set():
                self.stop()
            with self.process.stdout as stream:
                for line in stream:
                    if line.startswith("JSON_REPORT\t"):
                        try:
                            report = json.loads(line.split("\t", 1)[1])
                            if report.get("event") != "monitoring_update" or report.get("schema_version") != 1 or not isinstance(report.get("samples"), list):
                                raise ValueError("Unsupported report schema")
                            with self.lock:
                                self.latest = report
                        except (ValueError, TypeError, AttributeError) as exc:
                            self.output.emit(f"Invalid JSON report: {exc}")
                    else:
                        self.output.emit(line)
            self.finished_with_code.emit(self.process.wait())
        except Exception as exc:
            self.failed.emit(str(exc))
        finally:
            if self.process is not None:
                if self.process.poll() is None:
                    self.stop()
                self.process.wait()
                self.process.stdin.close()


class SampleModel(QAbstractTableModel):
    headers = ("Sample", "Reads", "Status", "Read length distribution", "ETA", "Ignored for ETA")
    def __init__(self, parent=None):
        super().__init__(parent)
        self.rows = []
        self.read_max = self.eta_max = self.length_max = 1

    def rowCount(self, parent=QModelIndex()):
        return 0 if parent.isValid() else len(self.rows)

    def columnCount(self, parent=QModelIndex()):
        return 0 if parent.isValid() else len(self.headers)

    def headerData(self, section, orientation, role=Qt.DisplayRole):
        if orientation == Qt.Horizontal and role == Qt.DisplayRole:
            return self.headers[section]

    def update_report(self, report):
        rows = [dict(r) for r in report.get("samples", [])]
        self.read_max = max([1, report.get("target_reads", 0)] + [r["reads"] for r in rows])
        self.eta_max = max([1] + [r["eta_minutes"] for r in rows if r.get("eta_minutes") is not None])
        self.length_max = max([1] + [int(k) for r in rows for k in r.get("read_length_counts", {})])
        for r in rows:
            bins = [0]*40
            for k, v in r.get("read_length_counts", {}).items():
                bins[min(39, int(k)*40//self.length_max)] += v
            r["bins"] = bins
        if [r["sample"] for r in self.rows] == [r["sample"] for r in rows]:
            self.rows = rows
            if rows:
                self.dataChanged.emit(self.index(0,0), self.index(len(rows)-1,5))
        else:
            self.beginResetModel(); self.rows = rows; self.endResetModel()

    def data(self, index, role=Qt.DisplayRole):
        if not index.isValid(): return None
        r = self.rows[index.row()]; c = index.column()
        eta = r.get("eta_minutes")
        values = [r["sample"], r["reads"], r["status"], r.get("avg_read_length"), eta, bool(r.get("ignored_for_ETA"))]
        if role == Qt.UserRole:
            return values[c] if values[c] is not None else float("inf")
        if role == Qt.DisplayRole:
            return [r["sample"], f'{r["reads"]:,}', r["status"], "", "Completed" if r.get("target_reached") else r.get("eta_display", "NA"), str(values[5])][c]
        if role == Qt.ToolTipRole:
            if c == 3:
                avg = r.get("avg_read_length")
                return f"Mean: {avg:,.1f} bp; shared axis 0–{self.length_max:,} bp. Double-click for details." if avg is not None else "No assigned reads"
            return str(self.data(index, Qt.DisplayRole))


class ResponsiveTable(QTableView):
    """Fit content first, then distribute spare viewport width."""
    def __init__(self, parent=None):
        super().__init__(parent)
        self._minimum_widths = [160, 120, 70, 200, 120, 110]
        self._weights = [2, 3, 1, 5, 3, 1]
        self._resize_timer = QTimer(self)
        self._resize_timer.setSingleShot(True)
        self._resize_timer.timeout.connect(self.fit_columns)

    def schedule_fit(self, *args):
        self._resize_timer.start(0)

    def viewportEvent(self, event):
        result = super().viewportEvent(event)
        from PySide6.QtCore import QEvent
        if event.type() == QEvent.Type.Resize and hasattr(self, "_resize_timer"):
            self.schedule_fit()
        return result

    def fit_columns(self):
        proxy = self.model()
        if proxy is None:
            return
        model = proxy.sourceModel()
        fm = self.fontMetrics()
        hfm = self.horizontalHeader().fontMetrics()
        widths = [max(m, hfm.horizontalAdvance(h) + 38)
                  for m, h in zip(self._minimum_widths, model.headers)]
        for row in model.rows:
            labels = [str(row["sample"]), f'{row["reads"]:,}', str(row["status"]),
                      f'{model.length_max:,} bp',
                      "✓ Completed" if row.get("target_reached") else
                      ("Unknown" if row.get("eta_minutes") is None else str(row.get("eta_display", "NA"))),
                      str(bool(row.get("ignored_for_ETA")))]
            for i, label in enumerate(labels):
                widths[i] = max(widths[i], fm.horizontalAdvance(label) + 28)
        spare = max(0, self.viewport().width() - sum(widths))
        total = sum(self._weights)
        extra = [spare * w // total for w in self._weights]
        extra[3] += spare - sum(extra)
        for i, (base, add) in enumerate(zip(widths, extra)):
            if self.columnWidth(i) != base + add:
                self.setColumnWidth(i, base + add)


class ChartDelegate(QStyledItemDelegate):
    def paint(self, painter, option, index):
        c = index.column()
        if c not in (1,2,3,4):
            return super().paint(painter, option, index)
        proxy = index.model(); model = proxy.sourceModel()
        r = model.rows[proxy.mapToSource(index).row()]
        painter.save(); painter.setRenderHint(QPainter.Antialiasing)
        painter.setClipRect(option.rect)
        selected = bool(option.state & QStyle.State_Selected)
        painter.fillRect(option.rect, QColor("#E5EFD6" if selected else "#FFFFFF" if index.row()%2 == 0 else "#F7F9F7"))
        box = QRectF(option.rect).adjusted(10,8,-10,-8)
        painter.setPen(QColor("#26352C"))
        def bar(fraction, color, label, marker=None):
            track = QRectF(box.x(), box.y()+25, box.width(), 11)
            painter.setPen(Qt.NoPen); painter.setBrush(QColor("#E4EAE5")); painter.drawRoundedRect(track,5,5)
            if fraction > 0:
                painter.setBrush(QColor(color)); painter.drawRoundedRect(QRectF(track.x(),track.y(),track.width()*min(1,fraction),track.height()),5,5)
            if marker is not None:
                painter.setPen(QColor("#26352C")); x=track.x()+track.width()*min(1,marker)
                painter.drawLine(QRectF(x,track.y()-3,0,17).topLeft(), QRectF(x,track.y()-3,0,17).bottomLeft())
            painter.setPen(QColor("#26352C")); painter.drawText(QRectF(box.x(),box.y(),box.width(),22),Qt.AlignLeft|Qt.AlignVCenter,label)
        if c == 1:
            bar(r["reads"]/model.read_max,"#70A719" if r.get("target_reached") else "#4385B5",f'{r["reads"]:,}',r.get("target_reads",0)/model.read_max)
        elif c == 2:
            painter.setPen(QColor("#39731C" if r.get("target_reached") else "#9A620C")); painter.drawText(box,Qt.AlignCenter,str(r["status"]))
        elif c == 3:
            bins=r["bins"]; peak=max(bins)
            if peak:
                w=box.width()/len(bins); h=box.height()-12
                painter.setPen(Qt.NoPen); painter.setBrush(QColor("#318C91"))
                for i,v in enumerate(bins):
                    if v: painter.drawRect(QRectF(box.x()+i*w,box.y()+h-h*v/peak,max(0.5,w-0.8),h*v/peak))
                painter.setPen(QColor("#65736A")); painter.drawText(QRectF(box.x(),box.bottom()-13,box.width(),14),Qt.AlignRight,f'{model.length_max:,} bp')
            else: painter.drawText(box,Qt.AlignCenter,"No reads")
        else:
            eta=r.get("eta_minutes")
            if r.get("target_reached"):
                painter.setPen(QColor("#39731C")); painter.drawText(box,Qt.AlignVCenter|Qt.AlignLeft,"✓ Completed")
            elif eta is None:
                painter.setPen(QColor("#778078")); painter.drawText(box,Qt.AlignVCenter|Qt.AlignLeft,"Unknown")
            else:
                color="#70A719" if eta<30 else "#B8A22B" if eta<60 else "#DF9236" if eta<180 else "#CB554D"
                bar(eta/model.eta_max,color,str(r.get("eta_display",eta)))
        painter.restore()


class HistogramWidget(QWidget):
    def __init__(self, counts):
        super().__init__(); self.counts=counts; self.setMinimumHeight(250)
    def paintEvent(self,event):
        p=QPainter(self); p.setRenderHint(QPainter.Antialiasing); p.fillRect(self.rect(),QColor("#FFFFFF"))
        area=QRectF(self.rect()).adjusted(65,20,-20,-45)
        maximum=max(1,self.counts[-1][0]); bins=[0]*50
        for k,v in self.counts: bins[min(49,k*50//maximum)]+=v
        peak=max(bins); w=area.width()/50
        p.setPen(Qt.NoPen); p.setBrush(QColor("#318C91"))
        for i,v in enumerate(bins):
            h=area.height()*v/peak; p.drawRect(QRectF(area.x()+i*w,area.bottom()-h,max(1,w-1),h))
        p.setPen(QColor("#26352C"))
        for i in range(6):
            x=area.x()+area.width()*i/5; p.drawText(QRectF(x-30,area.bottom()+5,60,20),Qt.AlignCenter,f"{maximum*i/5:,.0f}")
            y=area.bottom()-area.height()*i/5; p.drawText(QRectF(0,y-10,60,20),Qt.AlignRight|Qt.AlignVCenter,f"{peak*i/5:,.0f}")
        p.drawText(QRectF(area.x(),area.bottom()+23,area.width(),20),Qt.AlignCenter,"Read length (bp)")
        p.end()


class PoolingMonitorGUI(QWidget):
    def __init__(self):
        super().__init__()

        self.setWindowIcon(QIcon(str(resource_path("app_icon.ico"))))
        self.resize(1440, 900)
        self.setMinimumSize(940, 650)

        self.manager = None
        self.worker = None
        self.fastq_dir = QLineEdit()
        self.pairing = QLineEdit()
        self.gene_primers = QLineEdit()
        self.index_catalog = QLineEdit()
        self.csv_output = QLineEdit()
        self.demux_dir = QLineEdit()
        self.demux_enabled = QCheckBox("Enable demultiplexing (licensed)")
        self.demux_trim = QCheckBox("Trim reads (remove primers)")
        self.demux_trim.setChecked(False)
        self.demux_trim.setToolTip("Remove primers and external flanks; normalize trimmed inserts to forward orientation.")
        self.target = QLineEdit("15000")
        self.minutes_per_file = QLineEdit("10")

        # Advanced backend parameters. These are intentionally visible in the GUI
        # but only enabled when a valid paid licence is installed.
        self.window_size = QLineEdit("250")
        self.max_index_distance = QLineEdit("80")
        self.max_primer_variants = QLineEdit("4096")
        self.report_every = QLineEdit("10000")
        self.ignore_sample_regex = QLineEdit("_NK|_PK")
        self.top_unexpected = QLineEdit("10")

        # Prevent accidental non-numeric values in integer settings.
        self.window_size.setValidator(QIntValidator(1, 1000000, self))
        self.max_index_distance.setValidator(QIntValidator(0, 1000000, self))
        self.max_primer_variants.setValidator(QIntValidator(1, 1000000000, self))
        self.report_every.setValidator(QIntValidator(0, 1000000000, self))
        self.top_unexpected.setValidator(QIntValidator(1, 1000000, self))

        self.advanced_widgets = [
            self.window_size,
            self.max_index_distance,
            self.max_primer_variants,
            self.report_every,
            self.ignore_sample_regex,
            self.index_catalog,
            self.csv_output,
            self.top_unexpected,
        ]

        self.status = QLabel("Ready")
        self.output = QTextEdit()
        self.output.setReadOnly(True)
        self.license_badge = QLabel()

        self.build_ui()
        self.apply_style()
        self.refresh_license_ui()
            
    def build_ui(self):
        root = QVBoxLayout(self)
        root.setContentsMargins(18,18,18,18)
        root.setSpacing(12)
        root.addLayout(self.build_header())
        cards = QHBoxLayout()
        self.kpis = {}
        for key, label in [("total","TOTAL READS"),("assigned","ASSIGNED"),("completed","COMPLETED"),("eta","OVERALL ETA")]:
            card = QFrame(); card.setObjectName("kpiCard")
            layout=QVBoxLayout(card); caption=QLabel(label); caption.setObjectName("kpiCaption")
            value=QLabel("—"); value.setObjectName("kpiValue")
            layout.addWidget(caption); layout.addWidget(value); cards.addWidget(card,1); self.kpis[key]=value
        root.addLayout(cards)
        controls=QHBoxLayout()
        self.settings_button=QPushButton("Hide settings"); self.settings_button.setObjectName("manualButton")
        self.settings_button.clicked.connect(self.toggle_settings)
        self.search=QLineEdit(); self.search.setPlaceholderText("Filter samples…")
        self.scale_label=QLabel("Waiting for report")
        controls.addWidget(self.settings_button); controls.addWidget(self.search,1); controls.addWidget(self.scale_label)
        root.addLayout(controls)
        self.settings_scroll=QScrollArea(); self.settings_scroll.setWidgetResizable(True)
        self.input_card=self.build_input_card(); self.settings_scroll.setWidget(self.input_card); self.settings_scroll.setMaximumHeight(330)
        root.addWidget(self.settings_scroll)
        self.trial_note=QLabel("Trial mode: sample counts may be limited by the backend. Zero reads do not necessarily indicate absent samples.")
        self.trial_note.setWordWrap(True); root.addWidget(self.trial_note)
        self.model=SampleModel(self); self.proxy=QSortFilterProxyModel(self)
        self.proxy.setSourceModel(self.model); self.proxy.setSortRole(Qt.UserRole); self.proxy.setFilterKeyColumn(0); self.proxy.setFilterCaseSensitivity(Qt.CaseInsensitive)
        self.search.textChanged.connect(self.proxy.setFilterFixedString)
        self.table=ResponsiveTable(); self.table.setModel(self.proxy); self.table.setItemDelegate(ChartDelegate(self.table)); self.table.setSortingEnabled(True); self.table.sortByColumn(0,Qt.AscendingOrder)
        self.table.setAlternatingRowColors(True); self.table.setShowGrid(False); self.table.verticalHeader().hide(); self.table.verticalHeader().setDefaultSectionSize(64)
        header=self.table.horizontalHeader(); header.setSectionResizeMode(QHeaderView.Fixed); header.setStretchLastSection(False)
        self.model.modelReset.connect(self.table.schedule_fit)
        self.model.dataChanged.connect(self.table.schedule_fit)
        self.table.schedule_fit()
        self.table.doubleClicked.connect(self.show_histogram)
        root.addWidget(self.table,1)
        bottom=QHBoxLayout(); self.processed=QLabel("Processed files: —"); bottom.addWidget(self.processed); bottom.addStretch()
        self.logs_button=QPushButton("View logs"); self.logs_button.setObjectName("manualButton"); self.logs_button.clicked.connect(self.toggle_logs); bottom.addWidget(self.logs_button)
        self.stop_button=QPushButton("Stop"); self.stop_button.setObjectName("manualButton"); self.stop_button.setEnabled(False); self.stop_button.clicked.connect(self.stop_clicked); bottom.addWidget(self.stop_button)
        root.addLayout(bottom)
        self.output.setObjectName("console"); self.output.document().setMaximumBlockCount(20000); self.output.setMaximumHeight(230); self.output.hide(); root.addWidget(self.output)
        root.addLayout(self.build_footer())
        self.report_timer=QTimer(self); self.report_timer.setInterval(500); self.report_timer.timeout.connect(self.poll_report); self.report_timer.start()
        self.received_report=False

    def toggle_settings(self):
        visible=self.settings_scroll.isHidden(); self.settings_scroll.setVisible(visible); self.settings_button.setText("Hide settings" if visible else "Settings")

    def toggle_logs(self):
        visible=self.output.isHidden(); self.output.setVisible(visible); self.logs_button.setText("Hide logs" if visible else "View logs")

    def poll_report(self):
        if self.worker is None: return
        report=self.worker.take_report()
        if report is None: return
        try:
            self.model.update_report(report)
            self.kpis["total"].setText(f'{report["total_reads"]:,}')
            self.kpis["assigned"].setText(f'{report["assigned_percent"]:.1f}%')
            self.kpis["completed"].setText(f'{report["completed_samples"]} / {report["total_samples"]}')
            self.kpis["eta"].setText(report.get("overall_eta_display") or "Unknown")
            self.processed.setText(f'Processed files: {report.get("fastq_chunks", "—")}  |  Updated {datetime.now():%H:%M:%S}')
            self.scale_label.setText(f'Target: {report["target_reads"]:,}  |  Length axis: 0–{self.model.length_max:,} bp')
            self.received_report=True
        except (KeyError, ValueError, TypeError) as exc:
            self.log(f"Cannot display report: {exc}")

    def show_histogram(self, index):
        if not index.isValid(): return
        r=self.model.rows[self.proxy.mapToSource(index).row()]
        counts=sorted((int(k),v) for k,v in r.get("read_length_counts",{}).items())
        if not counts: return
        dialog=QDialog(self); dialog.setWindowTitle(r["sample"] + " — read lengths"); dialog.resize(760,440)
        layout=QVBoxLayout(dialog)
        n=sum(v for _,v in counts); mean=sum(k*v for k,v in counts)/n
        cumulative=0; median=None
        for k,v in counts:
            cumulative+=v
            if cumulative>=n/2: median=k; break
        layout.addWidget(QLabel(f'{n:,} reads  |  Mean {mean:,.1f} bp  |  Median (lower) {median:,} bp'))
        layout.addWidget(HistogramWidget(counts),1)
        close=QPushButton("Close"); close.clicked.connect(dialog.accept); layout.addWidget(close); dialog.exec()

    def stop_clicked(self):
        worker = self.worker
        if worker and worker.isRunning() and worker.stop_requested.is_set():
            if QMessageBox.question(self, "Force stop?", "Force stopping may corrupt open FASTQ files. Restart monitoring to regenerate them. Force stop now?") == QMessageBox.Yes:
                if worker.isRunning():
                    worker.force_stop()
                    self.stop_button.setEnabled(False)
            return
        self.stop_run()

    def stop_run(self):
        if self.worker and self.worker.isRunning():
            self.status.setText("● Stopping safely…")
            self.stop_button.setText("Force stop")
            self.worker.stop()

    def closeEvent(self,event):
        if self.worker and self.worker.isRunning():
            self.stop_run(); event.ignore(); self.log("Monitoring is stopping; close again when stopped.")
        else: event.accept()

    def build_header(self):
        layout = QHBoxLayout()
        layout.setSpacing(18)

        logo = QLabel()
        logo_path = resource_path("Seqme-logo-colour.png")
        if logo_path.exists():
            pixmap = QPixmap(str(logo_path)).scaledToWidth(150, Qt.SmoothTransformation)
            logo.setPixmap(pixmap)
        else:
            logo.setText("SEQme")
            logo.setObjectName("fallbackLogo")

        layout.addWidget(logo, 0, Qt.AlignLeft | Qt.AlignVCenter)

        title_box = QVBoxLayout()
        title_box.setSpacing(4)
        title = QLabel("ONT Pooling Monitor")
        title.setObjectName("titleLabel")
        subtitle = QLabel("Live custom barcode monitoring for Oxford Nanopore runs")
        subtitle.setObjectName("subtitleLabel")
        title_box.addWidget(title)
        title_box.addWidget(subtitle)
        layout.addLayout(title_box, stretch=1)

        self.license_badge.setObjectName("demoLabel")
        layout.addWidget(self.status)
        layout.addWidget(self.license_badge, 0, Qt.AlignRight | Qt.AlignTop)

        licence_button = QPushButton("Licence")
        licence_button.setObjectName("manualButton")
        licence_button.clicked.connect(self.show_licence_dialog)
        layout.addWidget(licence_button, 0, Qt.AlignRight | Qt.AlignTop)

        manual_button = QPushButton("Help")
        manual_button.setObjectName("manualButton")
        manual_button.clicked.connect(self.show_manual)
        layout.addWidget(manual_button, 0, Qt.AlignRight | Qt.AlignTop)
        return layout

    def build_input_card(self):
        card = QFrame()
        card.setObjectName("inputCard")
        grid = QGridLayout(card)
        grid.setContentsMargins(18, 18, 18, 18)
        grid.setHorizontalSpacing(16)
        grid.setVerticalSpacing(14)

        self.add_path_row(grid, 0, "FASTQ directory", self.fastq_dir, self.pick_fastq_dir)
        self.add_path_row(grid, 1, "Index TSV", self.pairing, self.pick_pairing)
        self.add_path_row(grid, 2, "Primer TSV", self.gene_primers, self.pick_gene_primers)
        self.index_catalog_button = self.add_path_row(
            grid, 3, "Index catalogue TSV", self.index_catalog, self.pick_index_catalog
        )
        self.csv_output_button = self.add_path_row(
            grid, 4, "Results CSV", self.csv_output, self.pick_csv_output, button_text="Save as"
        )

        grid.addWidget(QLabel("Target reads"), 5, 0)
        grid.addWidget(self.target, 5, 1)
        grid.addWidget(QLabel("Minutes per FASTQ file"), 5, 2)
        grid.addWidget(self.minutes_per_file, 5, 3)

        # Paid-licence-only advanced settings. They remain visible in trial mode so
        # customers know the options exist, but are disabled until activation.
        advanced_title = QLabel("Advanced settings")
        advanced_title.setObjectName("advancedTitle")
        grid.addWidget(advanced_title, 6, 0, 1, 4)

        self.advanced_note = QLabel(
            "Available after licence activation. The optional index catalogue enables "
            "unexpected-index detection using the same primer/index rules as expected samples."
        )
        self.advanced_note.setWordWrap(True)
        self.advanced_note.setObjectName("advancedNote")
        grid.addWidget(self.advanced_note, 7, 0, 1, 4)

        grid.addWidget(QLabel("Sequence window"), 8, 0)
        grid.addWidget(self.window_size, 8, 1)
        grid.addWidget(QLabel("Max index distance"), 8, 2)
        grid.addWidget(self.max_index_distance, 8, 3)

        grid.addWidget(QLabel("Max primer variants"), 9, 0)
        grid.addWidget(self.max_primer_variants, 9, 1)
        grid.addWidget(QLabel("Report every reads"), 9, 2)
        grid.addWidget(self.report_every, 9, 3)

        regex_label = QLabel("Ignore samples for ETA (regex)")
        regex_help = QLabel("Examples: _NK|_PK   or   _NK$|_PK$")
        regex_help.setObjectName("fieldHelp")
        grid.addWidget(regex_label, 10, 0)
        grid.addWidget(self.ignore_sample_regex, 10, 1, 1, 2)
        grid.addWidget(regex_help, 10, 3)

        grid.addWidget(QLabel("Top unexpected indices"), 11, 0)
        grid.addWidget(self.top_unexpected, 11, 1)
        unexpected_help = QLabel("Reported only when an index catalogue is provided")
        unexpected_help.setObjectName("fieldHelp")
        grid.addWidget(unexpected_help, 11, 2, 1, 2)

        self.run_button = QPushButton("Run monitoring")
        self.run_button.setObjectName("runButton")
        self.run_button.clicked.connect(self.run_script)
        grid.addWidget(self.demux_enabled, 12, 0, 1, 4)
        self.demux_button = self.add_path_row(grid, 13, "Demux directory", self.demux_dir, self.pick_demux_dir)
        grid.addWidget(self.demux_trim, 14, 0, 1, 4)
        note = QLabel("Restart replaces previously exported FASTQs in this directory.")
        note.setWordWrap(True)
        grid.addWidget(note, 15, 0, 1, 4)
        self.demux_enabled.toggled.connect(self.update_demux_controls)
        grid.addWidget(self.run_button, 16, 0, 1, 2)

        grid.setColumnStretch(1, 1)
        grid.setColumnStretch(2, 1)
        return card

    def add_path_row(self, grid, row, label_text, line_edit, callback, button_text="Browse"):
        label = QLabel(label_text)
        browse = QPushButton(button_text)
        browse.setObjectName("browseButton")
        browse.clicked.connect(callback)
        grid.addWidget(label, row, 0)
        grid.addWidget(line_edit, row, 1, 1, 2)
        grid.addWidget(browse, row, 3)
        return browse

    def build_output_area(self):
        layout = QVBoxLayout()
        layout.setSpacing(8)
        top = QHBoxLayout()
        label = QLabel("Command output")
        self.status.setObjectName("statusLabel")
        top.addWidget(label)
        top.addStretch()
        top.addWidget(self.status)
        self.output.setObjectName("console")
        self.output.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        layout.addLayout(top)
        layout.addWidget(self.output)
        return layout

    def build_footer(self):
        layout = QHBoxLayout()
        self.footer_left = QLabel()
        self.footer_left.setObjectName("footerLabel")
        right = QLabel("www.seqme.eu")
        right.setObjectName("footerLabel")
        layout.addWidget(self.footer_left)
        layout.addStretch()
        layout.addWidget(right)
        return layout

    def apply_style(self):
        app = QApplication.instance()
        app.setFont(QFont("Ubuntu", 10))
        self.setStyleSheet(f"""
            QSplitter::handle:vertical {{background: #D5DDD0; height: 10px; margin-left: 4px; margin-right: 4px; border-radius: 4px;}}
            QSplitter::handle:vertical:hover {{background: #7DBA12;}}
            QScrollArea {{border: none; background: transparent;}}
            QScrollArea > QWidget > QWidget {{background: transparent;}}
            QWidget {{ background: {BG}; color: {TEXT}; font-size: 14px; }}
            #kpiCard {{ background: white; border: 1px solid {BORDER}; border-radius: 12px; }}
            #kpiCaption {{ color: #65736A; font-size: 12px; font-weight: 700; }}
            #kpiValue {{ color: #26352C; font-size: 30px; font-weight: 700; }}
            QTableView {{ background: white; alternate-background-color: #F7F9F7; border: 1px solid {BORDER}; selection-background-color: #E5EFD6; selection-color: #26352C; }}
            QHeaderView::section {{ background: #E8EFE5; color: #26352C; padding: 10px; border: none; font-weight: 700; }}
            #mainCard {{ background: {CARD}; border-radius: 18px; }}
            #inputCard {{ background: {CARD}; border: 1px solid {BORDER}; border-radius: 16px; }}
            QLabel {{ background: transparent; }}
            #titleLabel {{ color: {DARK}; font-size: 28px; font-weight: 700; }}
            #subtitleLabel {{ color: {MUTED}; font-size: 15px; }}
            #advancedTitle {{ color: {DARK}; font-size: 16px; font-weight: 700; margin-top: 4px; }}
            #advancedNote, #fieldHelp {{ color: {MUTED}; font-size: 12px; }}
            #demoLabel {{ color: {SEQME_GREEN}; font-size: 15px; font-weight: 700; letter-spacing: 1px; }}
            #fallbackLogo {{ color: {SEQME_GREEN}; font-size: 32px; font-weight: 800; }}
            QLineEdit {{ background: white; border: 1px solid #C9D2C9; border-radius: 10px; padding: 9px 12px; font-size: 14px; }}
            QLineEdit:focus {{ border: 2px solid {SEQME_GREEN}; }}
            QLineEdit:disabled {{ background: #EEF1EE; color: #8A918A; border: 1px solid #D9DEDA; }}
            QPushButton {{ border-radius: 12px; padding: 9px 18px; font-weight: 600; }}
            #runButton {{ background: {SEQME_GREEN}; color: white; font-size: 15px; padding: 12px 24px; }}
            #runButton:hover {{ background: {SEQME_GREEN_DARK}; }}
            #browseButton {{ background: #ECF2E7; color: {DARK}; border: 1px solid #D7E2D2; }}
            #browseButton:hover {{ background: #DDEBD5; }}
            #manualButton {{ background: #ECF2E7; color: #231F20; border: 1px solid #D7E2D2; border-radius: 10px; padding: 8px 16px; font-weight: 600; }}
            #manualButton:hover {{ background: #DDEBD5; }}
            #console {{ background: {CONSOLE_BG}; color: {CONSOLE_FG}; border-radius: 14px; padding: 12px; font-family: "Ubuntu Mono", "DejaVu Sans Mono", monospace; font-size: 13px; }}
            #statusLabel {{ color: {MUTED}; font-size: 13px; }}
            #footerLabel {{ color: {MUTED}; font-size: 12px; }}
        """)

    def refresh_license_ui(self):
        context = get_license_context()
        payload = context.payload or {}
        self.trial_note.setVisible(not context.is_licensed)

        advanced_enabled = context.allows(CAP_ADVANCED_SETTINGS)
        eta_regex_enabled = context.allows(CAP_ETA_REGEX)
        csv_enabled = context.allows(CAP_CSV_EXPORT)
        unexpected_enabled = context.allows(CAP_UNEXPECTED_INDEX_DETECTION)

        self.demux_allowed = context.allows(CAP_DEMUX_EXPORT) and context.allows(CAP_FULL_INDEX_DETECTION)
        if not self.demux_allowed:
            self.demux_enabled.setChecked(False)
        self.demux_enabled.setEnabled(self.demux_allowed)
        self.update_demux_controls()
        self.window_size.setEnabled(advanced_enabled)
        self.max_index_distance.setEnabled(advanced_enabled)
        self.max_primer_variants.setEnabled(advanced_enabled)
        self.report_every.setEnabled(advanced_enabled)
        self.ignore_sample_regex.setEnabled(eta_regex_enabled)
        self.csv_output.setEnabled(csv_enabled)
        self.csv_output_button.setEnabled(csv_enabled)
        self.index_catalog.setEnabled(unexpected_enabled)
        self.index_catalog_button.setEnabled(unexpected_enabled)
        self.top_unexpected.setEnabled(unexpected_enabled)

        if context.is_licensed:
            self.setWindowTitle("SEQme ONT Pooling Monitor")
            self.license_badge.setText("LICENSED")
            customer = payload.get("customer", "")
            self.footer_left.setText(
                f"SEQme licensed build — {customer}" if customer else "SEQme licensed build"
            )
            self.advanced_note.setText(
                "Licensed capabilities are enabled according to the installed licence. "
                "CSV export, advanced settings and unexpected-index detection are "
                "independently verified by the backend."
            )
            if csv_enabled and self.fastq_dir.text().strip() and not self.csv_output.text().strip():
                self.csv_output.setText(
                    str(Path(self.fastq_dir.text().strip()) / "pooling_monitor_results.csv")
                )
        else:
            self.setWindowTitle("SEQme ONT Pooling Monitor — Trial")
            self.license_badge.setText("TRIAL VERSION")
            self.footer_left.setText("SEQme trial build")
            self.advanced_note.setText(
                "CSV export, unexpected-index detection and advanced settings are available "
                "after licence activation. Trial mode uses backend defaults."
            )

    def show_licence_dialog(self):
        LicenceDialog(self).exec()

    def pick_fastq_dir(self):
        path = QFileDialog.getExistingDirectory(self, "Select FASTQ directory")
        if path:
            self.fastq_dir.setText(path)
            context = get_license_context()
            if context.allows(CAP_CSV_EXPORT) and not self.csv_output.text().strip():
                self.csv_output.setText(str(Path(path) / "pooling_monitor_results.csv"))

    def pick_pairing(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "Select pairing TSV", "", "TSV files (*.tsv);;Text files (*.txt);;All files (*)"
        )
        if path:
            self.pairing.setText(path)

    def pick_gene_primers(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "Select gene primers TSV", "", "TSV files (*.tsv);;Text files (*.txt);;All files (*)"
        )
        if path:
            self.gene_primers.setText(path)

    def pick_index_catalog(self):
        path, _ = QFileDialog.getOpenFileName(
            self,
            "Select index catalogue TSV",
            "",
            "TSV files (*.tsv);;Text files (*.txt);;All files (*)",
        )
        if path:
            self.index_catalog.setText(path)

    def update_demux_controls(self, *args):
        enabled = getattr(self, "demux_allowed", False) and self.demux_enabled.isChecked()
        for widget in (self.demux_dir, self.demux_button, self.demux_trim):
            widget.setEnabled(enabled)

    def pick_demux_dir(self):
        path = QFileDialog.getExistingDirectory(self, "Select demultiplexing output directory", self.demux_dir.text())
        if path:
            self.demux_dir.setText(path)

    def pick_csv_output(self):
        suggested = self.csv_output.text().strip() or "pooling_monitor_results.csv"
        path, _ = QFileDialog.getSaveFileName(
            self, "Save results CSV", suggested, "CSV files (*.csv);;All files (*)"
        )
        if path:
            if not path.lower().endswith(".csv"):
                path += ".csv"
            self.csv_output.setText(path)

    def show_manual(self):
        try:
            manual_html, manual_path = read_manual_html()
        except (OSError, UnicodeError) as exc:
            QMessageBox.critical(self, "Manual unavailable", f"The manual could not be loaded:\n{exc}")
            return

        dialog = QDialog(self)
        dialog.setWindowTitle("ONT Pooling Monitor Manual")
        dialog.resize(850, 650)
        dialog.setMinimumSize(700, 500)
        layout = QVBoxLayout(dialog)
        layout.setContentsMargins(20, 20, 20, 20)

        manual = QTextBrowser()
        manual.setOpenExternalLinks(True)
        manual.setObjectName("manualBrowser")
        manual.setSearchPaths([str(manual_path.parent)])
        manual.setHtml(manual_html)

        close_button = QPushButton("Close")
        close_button.clicked.connect(dialog.accept)
        layout.addWidget(manual)
        layout.addWidget(close_button, alignment=Qt.AlignRight)
        dialog.exec()
        
    def log(self, text):
        scrollbar = self.output.verticalScrollBar()

        # Check whether the user was already close to the bottom
        # before inserting the new text.
        at_bottom = (
            scrollbar.value()
            >= scrollbar.maximum() - 10
        )

        clean_text = text.rstrip("\n")
        cursor = self.output.textCursor()
        cursor.movePosition(QTextCursor.End)
        cursor.insertText(clean_text + "\n")

        # Auto-scroll only if the user was already following
        # the newest output.
        if at_bottom:
            scrollbar.setValue(scrollbar.maximum())


    def run_script(self):
        if self.worker and self.worker.isRunning(): return
        backend = get_backend_binary()
        if not backend.exists():
            QMessageBox.critical(self, "Missing backend", f"Cannot find backend binary:\n{backend}")
            self.status.setText("Backend missing")
            return

        if (
            not self.fastq_dir.text().strip()
            or not self.pairing.text().strip()
            or not self.gene_primers.text().strip()
        ):
            QMessageBox.warning(
                self,
                "Missing input",
                "Please select FASTQ directory, Index TSV and Primer TSV.",
            )
            return

        context = get_license_context()
        licensed = context.is_licensed

        # Validate only controls enabled by individual paid capabilities.
        if context.allows(CAP_ADVANCED_SETTINGS):
            for label, field in [
                ("Sequence window", self.window_size),
                ("Max index distance", self.max_index_distance),
                ("Max primer variants", self.max_primer_variants),
                ("Report every reads", self.report_every),
            ]:
                if not field.text().strip():
                    QMessageBox.warning(
                        self, "Invalid advanced setting", f"{label} cannot be empty."
                    )
                    return

        if context.allows(CAP_UNEXPECTED_INDEX_DETECTION):
            if not self.top_unexpected.text().strip():
                QMessageBox.warning(
                    self, "Invalid advanced setting", "Top unexpected indices cannot be empty."
                )
                return

        ignore_regex = ""
        if context.allows(CAP_ETA_REGEX):
            ignore_regex = self.ignore_sample_regex.text().strip()
            if ignore_regex:
                try:
                    re.compile(ignore_regex)
                except re.error as exc:
                    QMessageBox.warning(
                        self,
                        "Invalid sample regex",
                        "The Ignore samples for ETA regex is invalid:\n\n" + str(exc),
                    )
                    return

        if self.demux_enabled.isChecked():
            if not (context.allows(CAP_DEMUX_EXPORT) and context.allows(CAP_FULL_INDEX_DETECTION)):
                QMessageBox.warning(self, "Licence required", "Demultiplexing requires a commercial licence with full index detection.")
                return
            if not self.demux_dir.text().strip():
                QMessageBox.warning(self, "Missing output", "Select a demultiplexing directory.")
                return
            src = Path(self.fastq_dir.text().strip()).expanduser().resolve()
            dst = Path(self.demux_dir.text().strip()).expanduser().resolve()
            if src == dst or src in dst.parents or dst in src.parents:
                QMessageBox.warning(self, "Invalid output", "FASTQ input and demultiplexing directories must not overlap.")
                return
            if (dst / ".pooling_monitor_demux.json").exists():
                if QMessageBox.question(self, "Regenerate demultiplexed reads?", "Previously exported FASTQs in this directory will be replaced. Continue?") != QMessageBox.Yes:
                    return
        if self.manager and not self.manager.can_start(self, context): return
        self.output.clear()
        self.model.update_report({})
        self.received_report=False
        for value in self.kpis.values(): value.setText("—")
        self.processed.setText("Processed files: —")
        self.status.setText("● Running")
        self.run_button.setEnabled(False); self.stop_button.setEnabled(True)
        self.input_card.setEnabled(False)
        self.settings_scroll.hide(); self.settings_button.setText("Settings")
        self.trial_note.setVisible(not licensed)

        cmd = [
            str(backend),
            "--json-report",
            "--fastq-dir", self.fastq_dir.text(),
            "--pairing", self.pairing.text(),
            "--gene-primers", self.gene_primers.text(),
            "--target", self.target.text(),
            "--minutes-per-file", self.minutes_per_file.text(),
        ]

        if self.demux_enabled.isChecked():
            cmd.extend(["--demux-dir", str(Path(self.demux_dir.text().strip()).expanduser().resolve())])
            if self.demux_trim.isChecked():
                cmd.append("--demux-trim")
        if context.allows(CAP_CSV_EXPORT) and self.csv_output.text().strip():
            cmd.extend(["--csv-output", self.csv_output.text().strip()])

        if context.allows(CAP_ADVANCED_SETTINGS):
            cmd.extend([
                "--window", self.window_size.text().strip(),
                "--max-index-distance", self.max_index_distance.text().strip(),
                "--max-primer-variants", self.max_primer_variants.text().strip(),
                "--report-every", self.report_every.text().strip(),
            ])
        if context.allows(CAP_ETA_REGEX) and ignore_regex:
            cmd.extend(["--ignore-sample-regex", ignore_regex])
        if context.allows(CAP_UNEXPECTED_INDEX_DETECTION):
            cmd.extend(["--top-unexpected", self.top_unexpected.text().strip()])
            if self.index_catalog.text().strip():
                cmd.extend(["--index-catalog", self.index_catalog.text().strip()])

        self.log("Running command:")
        self.log(" ".join(cmd))
        self.log("")
        self.log("Starting backend...")
        self.log(f"Backend path: {backend}")
        self.log(f"Working directory: {backend.parent}")
        self.log(f"Mode: {'licensed' if licensed else 'trial'}")
        if licensed and self.csv_output.text().strip():
            self.log(f"Results CSV: {self.csv_output.text().strip()}")
            if self.index_catalog.text().strip():
                base = str(Path(self.csv_output.text().strip()).with_suffix(""))
                self.log(f"Unexpected-index CSV: {base}_unexpected_indices.csv")
        if licensed and self.index_catalog.text().strip():
            self.log(f"Index catalogue: {self.index_catalog.text().strip()}")
        self.log("")

        self.worker = Worker(cmd, backend.parent)
        self.worker.output.connect(self.log)
        self.worker.failed.connect(self.on_failed)
        self.worker.finished_with_code.connect(self.on_finished)
        self.worker.finished.connect(self.restore_controls)
        self.worker.start()
    
    def restore_controls(self):
        self.input_card.setEnabled(True); self.run_button.setEnabled(True); self.stop_button.setEnabled(False); self.stop_button.setText("Stop"); self.refresh_license_ui()

    def on_failed(self,error):
        self.log(f"Error: {error}"); self.status.setText("● Error"); self.output.show(); self.logs_button.setText("Hide logs")

    def on_finished(self,code):
        self.poll_report()
        stopped=self.worker.stop_requested.is_set()
        self.log(f"Finished with exit code: {code}")
        self.status.setText("● Force stopped" if self.worker.forced else f"● Error ({code})" if code != 0 else "● Stopped" if stopped else "● Finished")
        if not self.received_report and not stopped:
            self.log("No structured reports received. Check that backend supports --json-report."); self.output.show(); self.logs_button.setText("Hide logs")


class FlowCellManager(QWidget):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("SEQme ONT Pooling Monitor — Flow cells")
        self.setWindowIcon(QIcon(str(resource_path("app_icon.ico"))))
        self.resize(1440, 940)
        self.closing = False
        self.counter = 0
        root = QVBoxLayout(self)
        controls = QHBoxLayout()
        self.summary = QLabel("Flow cells")
        controls.addWidget(self.summary, 1)
        for label, callback in [("+ Add flow cell", self.add_session), ("Rename", self.rename), ("Stop all", self.stop_all)]:
            button = QPushButton(label)
            button.clicked.connect(callback)
            controls.addWidget(button)
        root.addLayout(controls)
        self.tabs = QTabWidget()
        self.tabs.setMovable(True)
        self.tabs.setTabsClosable(True)
        self.tabs.tabCloseRequested.connect(self.remove)
        root.addWidget(self.tabs, 1)
        self.add_session()
        self.timer = QTimer(self)
        self.timer.timeout.connect(self.update_overview)
        self.timer.start(500)

    def sessions(self):
        return [self.tabs.widget(i) for i in range(self.tabs.count())]

    @staticmethod
    def active(s):
        return s.worker is not None and s.worker.isRunning()

    def add_session(self):
        self.counter += 1
        s = PoolingMonitorGUI()
        s.manager = self
        s.flow_name = f"Flow cell {self.counter}"
        self.tabs.addTab(s, s.flow_name)
        self.tabs.setCurrentWidget(s)

    def rename(self):
        s = self.tabs.currentWidget()
        if s is None: return
        name, ok = QInputDialog.getText(self, "Rename flow cell", "Display name:", text=s.flow_name)
        if ok and name.strip(): s.flow_name = name.strip()

    def can_start(self, s, context):
        if self.closing: return False
        others = [x for x in self.sessions() if x is not s and self.active(x)]
        if others and (not context.is_licensed or any(not x.licensed_at_start for x in others)):
            QMessageBox.warning(self, "Trial mode", "Only one trial session may run at a time in this window.")
            return False
        canonical = lambda p: os.path.normcase(os.path.realpath(os.path.expanduser(p.strip())))
        directory = canonical(s.fastq_dir.text())
        if not os.path.isdir(directory):
            QMessageBox.warning(self, "Invalid input", "Select an existing FASTQ directory.")
            return False
        csv = s.csv_output.text().strip()
        outputs = set()
        if csv and context.allows(CAP_CSV_EXPORT):
            path = canonical(csv)
            outputs = {path, os.path.splitext(path)[0] + "_unexpected_indices.csv"}
        demux = canonical(s.demux_dir.text()) if s.demux_enabled.isChecked() else None
        def overlaps(a, b):
            if not a or not b: return False
            try: return os.path.commonpath([a, b]) in (a, b)
            except ValueError: return False
        if demux and any(overlaps(demux, p) for p in outputs):
            QMessageBox.warning(self, "Conflicting output", "Keep CSV files outside the demultiplexing directory.")
            return False
        for x in others:
            other_demux = getattr(x, "active_demux", None)
            if (overlaps(demux, other_demux) or overlaps(demux, x.active_directory)
                    or overlaps(other_demux, directory)
                    or any(overlaps(demux, p) for p in x.active_outputs)
                    or any(overlaps(other_demux, p) for p in outputs)):
                QMessageBox.warning(self, "Conflicting session", "Use separate demultiplexing, input and CSV paths for each flow cell.")
                return False
            try: overlap = os.path.commonpath([directory, x.active_directory]) in (directory, x.active_directory)
            except ValueError: overlap = False
            if overlap or outputs & x.active_outputs:
                QMessageBox.warning(self, "Conflicting session", "Use separate FASTQ directories and CSV output files.")
                return False
        s.active_demux = demux
        s.active_directory = directory
        s.active_outputs = outputs
        s.licensed_at_start = context.is_licensed
        return True

    def update_overview(self):
        running = 0
        for i, s in enumerate(self.sessions()):
            running += int(self.active(s))
            label = s.flow_name + " · " + s.status.text()
            if s.received_report: label += " · " + s.kpis["completed"].text()
            self.tabs.setTabText(i, label)
            self.tabs.setTabToolTip(i, s.fastq_dir.text() + " | Reads: " + s.kpis["total"].text() + " | ETA: " + s.kpis["eta"].text())
        self.summary.setText(f"{running} active / {self.tabs.count()} flow cells")
        if self.closing and not running: self.close()

    def remove(self, index):
        s = self.tabs.widget(index)
        if self.active(s):
            QMessageBox.information(self, "Active session", "Stop this flow cell before removing it.")
            return
        self.tabs.removeTab(index)
        s.report_timer.stop()
        s.deleteLater()
        if not self.tabs.count(): self.add_session()

    def stop_all(self):
        for s in self.sessions(): s.stop_run()

    def closeEvent(self, event):
        if any(self.active(s) for s in self.sessions()):
            if not self.closing:
                if QMessageBox.question(self, "Exit", "Stop all monitoring and exit?") != QMessageBox.Yes:
                    event.ignore()
                    return
                self.closing = True
                self.stop_all()
            event.ignore()
        else: event.accept()


def main():
    app = QApplication(sys.argv)

    try:
        eula_text, eula_hash, eula_path = read_eula()
    except (OSError, UnicodeError) as exc:
        QMessageBox.critical(
            None,
            "Missing licence agreement",
            f"The application cannot start because the EULA could not be loaded:\n{exc}",
        )
        return 1

    if not has_current_eula_acceptance(eula_hash):
        dialog = EulaDialog(eula_text, eula_hash)
        if dialog.exec() != QDialog.Accepted or not dialog.accepted_successfully:
            return 0

    window = FlowCellManager()
    window.show()
    return app.exec()


if __name__ == "__main__":
    sys.exit(main())

