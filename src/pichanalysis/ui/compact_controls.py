"""Keep ordinary action controls at their Qt style's preferred size."""
from PySide6.QtCore import QEvent, QObject, QRect, QSize, Qt, QTimer
from PySide6.QtWidgets import (
    QAbstractSpinBox, QComboBox, QDialogButtonBox, QGridLayout, QGroupBox, QHBoxLayout, QLabel, QLayout,
    QPushButton, QSizePolicy, QTableWidget, QTabWidget, QToolButton, QToolTip, QVBoxLayout, QWidget,
)

from .scientific_table import size_scientific_headers


class ActionBar(QLayout):
    """Left-aligned toolbar that wraps actions when the window narrows."""

    def __init__(self):
        super().__init__()
        self._items = []
        self.setContentsMargins(0, 0, 0, 0)
        self.setSpacing(6)

    def addItem(self, item):
        self._items.append(item)

    def addStretch(self, stretch=0):
        # Space after the final action is already left unallocated.
        pass

    def count(self):
        return len(self._items)

    def itemAt(self, index):
        return self._items[index] if 0 <= index < len(self._items) else None

    def takeAt(self, index):
        return self._items.pop(index) if 0 <= index < len(self._items) else None

    def hasHeightForWidth(self):
        return True

    def heightForWidth(self, width):
        return self._arrange(QRect(0, 0, width, 0), measure=True)

    def setGeometry(self, rect):
        super().setGeometry(rect)
        self._arrange(rect, measure=False)

    def minimumSize(self):
        size = QSize(0, 0)
        for item in self._items:
            if not item.isEmpty():
                size = size.expandedTo(item.minimumSize())
        return size

    def sizeHint(self):
        return self.minimumSize()

    def _arrange(self, rect, *, measure):
        x, y, height = rect.x(), rect.y(), 0
        spacing = self.spacing()
        for item in self._items:
            if item.isEmpty():
                continue
            size = item.sizeHint().boundedTo(item.maximumSize()).expandedTo(item.minimumSize())
            width = min(size.width(), rect.width())
            if x > rect.x() and x + width > rect.x() + rect.width():
                x, y, height = rect.x(), y + height + spacing, 0
            if not measure:
                item.setGeometry(QRect(x, y, width, size.height()))
            x += width + spacing
            height = max(height, size.height())
        return y + height - rect.y()


class CurrentTabWidget(QTabWidget):
    """Size the viewport for its current page; other tabs may have larger forms."""

    def __init__(self):
        super().__init__()
        self._policies = {}
        self.setUsesScrollButtons(True)
        self.currentChanged.connect(self._update_policies)

    def tabInserted(self, index):
        self._policies[self.widget(index)] = self.widget(index).sizePolicy()
        self._update_policies()

    def _update_policies(self, *_):
        for index in range(self.count()):
            page = self.widget(index)
            policy = self._policies.get(page)
            if policy is None:
                continue
            if index == self.currentIndex():
                page.setSizePolicy(policy)
            else:
                page.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Ignored)
        self.updateGeometry()


class CompactControls(QObject):
    def eventFilter(self, widget, event):
        if event.type() == QEvent.Type.ToolTip and isinstance(widget, QWidget):
            table = widget.parentWidget()
            if isinstance(table, QTableWidget) and widget is table.viewport():
                item = table.itemAt(event.pos())
                if item and item.text() and not item.toolTip():
                    QToolTip.showText(event.globalPos(), item.text(), widget, table.visualItemRect(item))
                    return True
        if event.type() not in (QEvent.Type.Polish, QEvent.Type.Show):
            return False
        if isinstance(widget, QTableWidget) and event.type() == QEvent.Type.Show:
            if not self._preserve_table_layout(widget):
                self._size_table(widget)
            return False
        if isinstance(widget, QGroupBox) and widget.isCheckable() and "advanced" in widget.title().casefold():
            policy = widget.sizePolicy()
            policy.setVerticalPolicy(QSizePolicy.Policy.Maximum)
            widget.setSizePolicy(policy)
            return False
        if type(widget) is QLabel and len(widget.text()) > 85:
            widget.setWordWrap(True)
            return False
        if not isinstance(widget, (QPushButton, QToolButton, QAbstractSpinBox, QComboBox)):
            return False
        if widget.property("allowHorizontalExpansion"):
            return False
        policy = widget.sizePolicy()
        policy.setHorizontalPolicy(QSizePolicy.Policy.Preferred if isinstance(widget, QComboBox)
                                   else QSizePolicy.Policy.Fixed)
        policy.setHorizontalStretch(0)
        widget.setSizePolicy(policy)
        if isinstance(widget, QComboBox) and widget.maximumWidth() > 360:
            widget.setMaximumWidth(360)
            if widget.sizeHint().width() > 360:
                widget.setSizeAdjustPolicy(QComboBox.SizeAdjustPolicy.AdjustToMinimumContentsLengthWithIcon)
                widget.setMinimumContentsLength(28)
        parent = widget.parentWidget()
        if parent is not None and not isinstance(parent, QDialogButtonBox):
            self._align(parent.layout(), widget)
        return False

    @staticmethod
    def _preserve_table_layout(widget):
        while widget is not None:
            if widget.property("preserveTableLayout"):
                return True
            widget = widget.parentWidget()
        return False

    @staticmethod
    def _size_table(table):
        if not hasattr(table, "_column_sizing_timer"):
            timer = QTimer(table)
            timer.setSingleShot(True)
            timer.timeout.connect(lambda: size_scientific_headers(table))
            table._column_sizing_timer = timer
            model = table.model()
            for signal in (model.rowsInserted, model.columnsInserted, model.modelReset):
                signal.connect(lambda *_: timer.start(0))
            timer.start(0)

    def _align(self, layout, widget):
        if layout is None:
            return False
        for index in range(layout.count()):
            item = layout.itemAt(index)
            if item.widget() is widget:
                if isinstance(layout, (QVBoxLayout, QGridLayout)):
                    vertical = item.alignment() & Qt.AlignmentFlag.AlignVertical_Mask
                    layout.setAlignment(widget, vertical | Qt.AlignmentFlag.AlignLeft)
                elif isinstance(layout, QHBoxLayout) and all(
                    isinstance(layout.itemAt(position).widget(), (QPushButton, QToolButton))
                    for position in range(layout.count())
                ):
                    layout.addStretch()
                return True
            if self._align(item.layout(), widget):
                return True
        return False


def install_compact_controls(application):
    if not hasattr(application, "_compact_controls"):
        application._compact_controls = CompactControls(application)
        application.installEventFilter(application._compact_controls)
