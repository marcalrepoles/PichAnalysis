"""Card catalogue and in-memory navigation between existing analysis widgets."""
from dataclasses import dataclass
from typing import Callable

from PySide6.QtCore import QSize, Qt, Signal
from PySide6.QtGui import QPainter
from PySide6.QtWidgets import (
    QFrame, QGridLayout, QHBoxLayout, QLabel, QPushButton, QScrollArea,
    QSizePolicy, QStackedWidget, QToolButton, QVBoxLayout, QWidget,
)

from .navigation_icons import navigation_icon


@dataclass(frozen=True)
class AnalysisDestination:
    name: str
    description: str
    icon: str
    page: QWidget
    activate: Callable[[], None] | None = None


class _CardGrid(QWidget):
    def __init__(self, cards):
        super().__init__()
        self.cards = cards
        self.columns = 0
        self.grid = QGridLayout(self)
        self.grid.setContentsMargins(0, 0, 0, 0)
        self.grid.setSpacing(12)
        self.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Preferred)
        self._arrange(1)

    def _arrange(self, columns):
        if columns == self.columns:
            return
        for column in range(self.columns):
            self.grid.setColumnStretch(column, 0)
        for card in self.cards:
            self.grid.removeWidget(card)
        for index, card in enumerate(self.cards):
            self.grid.addWidget(card, index // columns, index % columns)
        for column in range(columns):
            self.grid.setColumnStretch(column, 1)
        self.columns = columns

    def resizeEvent(self, event):
        super().resizeEvent(event)
        self._arrange(max(1, min(4, (event.size().width() + 12) // 242)))


class _CardGlyph(QWidget):
    def __init__(self, icon):
        super().__init__()
        self.icon = navigation_icon(icon)
        self.setFixedSize(24, 24)

    def paintEvent(self, event):
        painter = QPainter(self)
        self.icon.paint(painter, self.rect().adjusted(1, 1, -1, -1))
        painter.end()


def _card(destination):
    card = QPushButton()
    card.setObjectName("analysisCard")
    card.setProperty("allowHorizontalExpansion", True)
    card.setCheckable(True)
    card.setCursor(Qt.CursorShape.PointingHandCursor)
    card.setAccessibleName(destination.name)
    card.setAccessibleDescription(destination.description)
    card.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
    card.setFixedHeight(108)
    card.setStyleSheet("""
        QPushButton#analysisCard {
            border: 1px solid palette(mid); border-radius: 7px;
            background: palette(base); color: palette(text);
        }
        QPushButton#analysisCard:hover {
            background: palette(alternate-base); border-color: palette(highlight);
        }
        QPushButton#analysisCard:focus, QPushButton#analysisCard:checked {
            border: 2px solid palette(highlight); background: palette(alternate-base);
        }
    """)
    body = QVBoxLayout(card)
    body.setContentsMargins(12, 8, 12, 8)
    body.setSpacing(3)
    heading = QHBoxLayout()
    glyph = _CardGlyph(destination.icon)
    title = QLabel(destination.name)
    title.setWordWrap(True)
    font = title.font()
    font.setBold(True)
    title.setFont(font)
    heading.addWidget(glyph)
    heading.addWidget(title, 1)
    body.addLayout(heading)
    description = QLabel(destination.description)
    description.setWordWrap(True)
    body.addWidget(description, 1)
    for label in (glyph, title, description):
        label.setAttribute(Qt.WidgetAttribute.WA_TransparentForMouseEvents)
    return card


class AnalysisNavigator(QWidget):
    destination_changed = Signal(str)

    def __init__(self, categories):
        super().__init__()
        self.destinations = {item.name: item for _, group in categories for item in group}
        self.cards = {}
        self._history = [None]
        self._position = 0
        self.stack = QStackedWidget()
        self.stack.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Ignored)
        catalogue = QWidget()
        layout = QVBoxLayout(catalogue)
        layout.setContentsMargins(12, 8, 12, 12)
        layout.setSpacing(10)
        for category, destinations in categories:
            title = QLabel(category)
            font = title.font()
            font.setBold(True)
            font.setPointSizeF(font.pointSizeF() + 1)
            title.setFont(font)
            layout.addWidget(title)
            cards = []
            for destination in destinations:
                card = _card(destination)
                card.clicked.connect(lambda _checked=False, name=destination.name: self.open(name))
                self.cards[destination.name] = card
                cards.append(card)
            layout.addWidget(_CardGrid(cards))
        layout.addStretch()
        self.home_page = QScrollArea()
        self.home_page.setWidgetResizable(True)
        self.home_page.setFrameShape(QFrame.Shape.NoFrame)
        self.home_page.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.home_page.setWidget(catalogue)
        self.stack.addWidget(self.home_page)
        for page in dict.fromkeys(item.page for item in self.destinations.values()):
            self.stack.addWidget(page)

        bar = QHBoxLayout()
        self.back_button = self._button("Back", "arrow-left", lambda: self._go(-1))
        self.forward_button = self._button("Forward", "arrow-right", lambda: self._go(1))
        self.home_button = self._button("Home", "house", lambda: self.open(None))
        for button in (self.back_button, self.forward_button, self.home_button):
            bar.addWidget(button)
        self.title = QLabel()
        font = self.title.font()
        font.setBold(True)
        self.title.setFont(font)
        bar.addWidget(self.title)
        bar.addStretch()
        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        outer.addLayout(bar)
        outer.addWidget(self.stack, 1)
        self._display()

    @staticmethod
    def _button(name, icon, callback):
        button = QToolButton()
        button.setIcon(navigation_icon(icon))
        button.setIconSize(QSize(18, 18))
        button.setToolTip(name)
        button.setAccessibleName(name)
        button.clicked.connect(callback)
        return button

    def currentWidget(self):
        return self.stack.currentWidget()

    def setCurrentWidget(self, widget):
        if widget == self.home_page:
            self.open(None)
            return
        for name, destination in self.destinations.items():
            if destination.page == widget:
                self.open(name)
                return

    def open(self, name):
        if name is not None and name not in self.destinations:
            return
        if self._history[self._position] != name:
            self._history[self._position + 1:] = [name]
            self._position += 1
        self._display()
        self.destination_changed.emit(name or "Analyses")

    def reset(self, name=None):
        self._history = [name if name in self.destinations else None]
        self._position = 0
        self._display()

    def restore_current(self):
        self._display()

    def _go(self, direction):
        target = self._position + direction
        if 0 <= target < len(self._history):
            self._position = target
            self._display()
            self.destination_changed.emit(self._history[target] or "Analyses")

    def _display(self):
        name = self._history[self._position]
        destination = self.destinations.get(name)
        self.stack.setCurrentWidget(destination.page if destination else self.home_page)
        if destination and destination.activate:
            destination.activate()
        if name is not None:
            for label, card in self.cards.items():
                card.setChecked(label == name)
        self.title.setText(name or "Analyses")
        self.back_button.setEnabled(self._position > 0)
        self.forward_button.setEnabled(self._position < len(self._history) - 1)
        self.home_button.setEnabled(name is not None)

