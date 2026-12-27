"""Resize figure previews independently of scientific figure exports."""
from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QPixmap
from PySide6.QtWidgets import (
    QDialog, QGraphicsItem, QGraphicsScene, QGraphicsView, QHBoxLayout, QLabel, QPushButton, QSizePolicy, QVBoxLayout, QWidget,
)


class ExpandedFigureView(QGraphicsView):
    zoom_changed = Signal(float)

    def __init__(self, pixmap):
        super().__init__()
        self.setScene(QGraphicsScene(self))
        self.setDragMode(QGraphicsView.DragMode.ScrollHandDrag)
        self.setResizeAnchor(QGraphicsView.ViewportAnchor.AnchorViewCenter)
        self.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Ignored)
        self.fitting = True
        self.setPixmap(pixmap)

    def setPixmap(self, pixmap):
        self._message = ""
        self.scene().clear()
        if not pixmap.isNull():
            self.scene().addPixmap(pixmap)
        self.setSceneRect(self.scene().itemsBoundingRect())
        if self.fitting:
            self.fit()

    def setText(self, text):
        self._message = text
        self.scene().clear()
        label = self.scene().addSimpleText(text)
        label.setFlag(QGraphicsItem.GraphicsItemFlag.ItemIgnoresTransformations)
        self.setSceneRect(self.scene().itemsBoundingRect())
        self.resetTransform()

    def text(self):
        return self._message

    def fit(self):
        self.fitting = True
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        if not self.sceneRect().isEmpty():
            self.fitInView(self.sceneRect(), Qt.AspectRatioMode.KeepAspectRatio)
            scale = self.transform().m11()
            if scale > 8:
                self.scale(8 / scale, 8 / scale)
        self.zoom_changed.emit(self.transform().m11())

    def zoom(self, factor=None):
        self.fitting = False
        old_scale = self.transform().m11()
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAsNeeded)
        self.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAsNeeded)
        if factor is None:
            self.resetTransform()
        else:
            level = max(.01, min(old_scale * factor, 8))
            self.scale(level / old_scale, level / old_scale)
        self.zoom_changed.emit(self.transform().m11())

    def wheelEvent(self, event):
        delta = event.angleDelta().y()
        if delta and not self.sceneRect().isEmpty():
            self.setTransformationAnchor(QGraphicsView.ViewportAnchor.AnchorUnderMouse)
            self.zoom(1.25 ** (delta / 120))
            self.setTransformationAnchor(QGraphicsView.ViewportAnchor.AnchorViewCenter)
            event.accept()
        else:
            super().wheelEvent(event)

    def resizeEvent(self, event):
        super().resizeEvent(event)
        if self.fitting:
            self.fit()


def fullscreen_diagram(splitter, view, *, fit=None, actual=None):
    """Move the live scene temporarily, retaining its zoom and overlays."""
    index = splitter.indexOf(view)
    if index < 0:
        return
    sizes = splitter.sizes()
    placeholder = QWidget()
    splitter.replaceWidget(index, placeholder)
    dialog = QDialog(splitter.window())
    dialog.setWindowTitle("Pathway diagram")
    layout = QVBoxLayout(dialog)
    actions = QHBoxLayout()
    for label, callback in (("Fit to Window", fit or view.fit), ("Actual Size", actual or (lambda: view.zoom())),
                            ("Exit Full Screen", dialog.reject)):
        button = QPushButton(label)
        button.clicked.connect(callback)
        actions.addWidget(button)
    actions.addStretch()
    layout.addLayout(actions)
    layout.addWidget(view, 1)

    def restore():
        layout.removeWidget(view)
        splitter.replaceWidget(index, view)
        splitter.setSizes(sizes)
        placeholder.deleteLater()
        view.show()
        dialog.deleteLater()

    dialog.finished.connect(restore)
    dialog.setModal(True)
    dialog.showFullScreen()


class FigurePreview(QLabel):
    def __init__(self, text=""):
        super().__init__(text)
        self._original = QPixmap()
        self.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.setSizePolicy(QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Ignored)
        self.setToolTip("Double-click to expand and zoom the figure.")

    def setPixmap(self, pixmap):
        self._original = QPixmap(pixmap)
        self._fit()

    def setText(self, text):
        self._original = QPixmap()
        super().setText(text)

    def _fit(self):
        area = self.contentsRect().size()
        ratio = self.devicePixelRatioF()
        fitted = self._original.scaled(
            area * ratio, Qt.AspectRatioMode.KeepAspectRatio,
            Qt.TransformationMode.SmoothTransformation,
        )
        fitted.setDevicePixelRatio(ratio)
        super().setPixmap(fitted)

    def resizeEvent(self, event):
        super().resizeEvent(event)
        if not self._original.isNull():
            self._fit()

    def mouseDoubleClickEvent(self, event):
        if self._original.isNull() or event.button() != Qt.MouseButton.LeftButton:
            return super().mouseDoubleClickEvent(event)
        self.show_expanded(self._original, self)

    @staticmethod
    def show_expanded(pixmap, parent):
        if pixmap.isNull():
            return
        dialog = QDialog(parent)
        dialog.setWindowTitle("Scientific figure")
        view = ExpandedFigureView(pixmap)
        layout = QVBoxLayout(dialog)
        bar = QHBoxLayout()
        layout.addLayout(bar)
        layout.addWidget(view, 1)

        for text, action in (
            ("Fit to window", view.fit), ("Actual size", lambda: view.zoom()),
            ("Zoom in", lambda: view.zoom(1.25)), ("Zoom out", lambda: view.zoom(.8)),
        ):
            button = QPushButton(text)
            button.clicked.connect(action)
            bar.addWidget(button)
        bar.addStretch()
        dialog.showMaximized()
        dialog.exec()
