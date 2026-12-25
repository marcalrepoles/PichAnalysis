"""Resize figure previews independently of scientific figure exports."""
from PySide6.QtCore import Qt
from PySide6.QtGui import QPixmap
from PySide6.QtWidgets import (
    QDialog, QHBoxLayout, QLabel, QPushButton, QScrollArea, QSizePolicy, QVBoxLayout,
)


class FigurePreview(QLabel):
    def __init__(self, text=""):
        super().__init__(text)
        self._original = QPixmap()
        self.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Expanding)
        self.setToolTip("Double-click to expand and zoom the figure.")

    def setPixmap(self, pixmap):
        self._original = QPixmap(pixmap)
        self._fit()

    def setText(self, text):
        self._original = QPixmap()
        super().setText(text)

    def _fit(self):
        super().setPixmap(self._original.scaled(
            self.contentsRect().size(), Qt.AspectRatioMode.KeepAspectRatio,
            Qt.TransformationMode.SmoothTransformation,
        ))

    def resizeEvent(self, event):
        super().resizeEvent(event)
        if not self._original.isNull():
            self._fit()

    def mouseDoubleClickEvent(self, event):
        if self._original.isNull() or event.button() != Qt.MouseButton.LeftButton:
            return super().mouseDoubleClickEvent(event)
        dialog = QDialog(self)
        dialog.setWindowTitle("Scientific figure")
        view = QLabel()
        scroll = QScrollArea()
        scroll.setWidget(view)
        scroll.setAlignment(Qt.AlignmentFlag.AlignCenter)
        layout = QVBoxLayout(dialog)
        bar = QHBoxLayout()
        layout.addLayout(bar)
        layout.addWidget(scroll, 1)
        scale = 1.0

        def zoom(value):
            nonlocal scale
            scale = max(0.05, min(float(value), 8.0))
            image = self._original.scaled(
                self._original.size() * scale, Qt.AspectRatioMode.KeepAspectRatio,
                Qt.TransformationMode.SmoothTransformation,
            )
            view.setPixmap(image)
            view.resize(image.size())

        def fit():
            viewport = scroll.viewport().size()
            zoom(min(viewport.width() / self._original.width(), viewport.height() / self._original.height()))

        for text, action in (
            ("Fit to window", fit), ("Actual size", lambda: zoom(1)),
            ("Zoom in", lambda: zoom(scale * 1.25)), ("Zoom out", lambda: zoom(scale / 1.25)),
        ):
            button = QPushButton(text)
            button.clicked.connect(action)
            bar.addWidget(button)
        bar.addStretch()
        dialog.showMaximized()
        fit()
        dialog.exec()
