"""Local Lucide icons rendered with the current Qt palette."""
from pathlib import Path

from PySide6.QtCore import QByteArray, QSize, Qt
from PySide6.QtGui import QIcon, QIconEngine, QPainter, QPalette, QPixmap
from PySide6.QtSvg import QSvgRenderer
from PySide6.QtWidgets import QApplication, QListWidget, QToolButton, QVBoxLayout, QWidget


class _SvgIcon(QIconEngine):
    def __init__(self, source):
        super().__init__()
        self.source = source

    def clone(self):
        return _SvgIcon(self.source)

    def paint(self, painter, rect, mode, state):
        palette = QApplication.palette()
        group = (QPalette.ColorGroup.Disabled if mode == QIcon.Mode.Disabled
                 else QPalette.ColorGroup.Active)
        role = QPalette.ColorRole.HighlightedText if mode == QIcon.Mode.Selected else QPalette.ColorRole.Text
        renderer = QSvgRenderer(QByteArray(self.source.replace(b"currentColor", palette.color(group, role).name().encode())))
        renderer.render(painter, rect)

    def pixmap(self, size, mode, state):
        pixmap = QPixmap(size)
        pixmap.fill(Qt.GlobalColor.transparent)
        painter = QPainter(pixmap)
        self.paint(painter, pixmap.rect(), mode, state)
        painter.end()
        return pixmap


def navigation_icon(name):
    source = Path(__file__).with_name("icons").joinpath(f"{name}.svg").read_bytes()
    return QIcon(_SvgIcon(source))


class SectionSidebar(QWidget):
    def __init__(self, sections):
        super().__init__()
        self._sections = sections
        self.collapsed = False
        self.toggle = QToolButton()
        self.toggle.setIconSize(QSize(19, 19))
        self.toggle.clicked.connect(self._toggle)
        self.navigation = QListWidget()
        self.navigation.setIconSize(QSize(20, 20))
        self.navigation.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.toggle, 0, Qt.AlignmentFlag.AlignLeft)
        layout.addWidget(self.navigation, 1)
        for index, (label, icon) in enumerate(sections):
            self.navigation.addItem(label)
            item = self.navigation.item(index)
            item.setIcon(navigation_icon(icon))
            item.setToolTip(label)
            item.setData(Qt.ItemDataRole.AccessibleTextRole, label)
            item.setSizeHint(QSize(0, 32))
        self._apply_mode()

    def _toggle(self):
        self.collapsed = not self.collapsed
        self._apply_mode()

    def _apply_mode(self):
        self.setFixedWidth(48 if self.collapsed else 180)
        self.toggle.setIcon(navigation_icon("panel-left-open" if self.collapsed else "panel-left-close"))
        label = "Expand sidebar" if self.collapsed else "Collapse sidebar"
        self.toggle.setToolTip(label)
        self.toggle.setAccessibleName(label)
        for index, (title, _) in enumerate(self._sections):
            self.navigation.item(index).setText("" if self.collapsed else title)
