"""Render descriptive figures from frozen tables without invoking an analysis."""
import json
from pathlib import Path
from uuid import uuid4

import pandas as pd
from PySide6.QtCore import QMarginsF, QRect, QSizeF, Qt
from PySide6.QtGui import QColor, QFontMetrics, QImage, QPageLayout, QPageSize, QPainter, QPdfWriter

from ..core.scientific_figures import frequency_pages, sha256


def regenerate_frequency(run, source, destination, label, count, page_size=20):
    root = run.source_path.resolve()
    source = Path(source).resolve()
    relative = source.relative_to(root)
    destination = Path(destination).resolve()
    if destination.is_relative_to(root):
        raise ValueError("Choose an export folder outside the frozen run.")
    directory = destination / f"frequency-{uuid4().hex}"
    directory.mkdir()
    manifest = {
        "module": run.module, "run_id": run.run_id, "snapshot": run.snapshot,
        "input_lineage": run.input_lineage, "source_table": relative.as_posix(),
        "run_metadata": run.metadata, "parameters": {"label": label, "count": count, "page_size": page_size},
        "exports": [], "status": "Failed",
    }
    try:
        manifest["source_sha256"] = sha256(source)
        pages = frequency_pages(pd.read_csv(source), label, count, page_size)
        if not pages:
            raise ValueError("The selected table contains no numeric counts.")
        for page, frame in enumerate(pages, 1):
            maximum = max(float(frame[count].max()), 1)
            if not frame[count].map(lambda n: 0 <= n < float("inf")).all():
                raise ValueError("Frequency counts must be finite and nonnegative.")
            height = 112 + 48 * len(frame)
            image = QImage(1440,height,QImage.Format.Format_RGB32)
            pdf = directory / f"frequency-{page:03}.pdf"
            writer=QPdfWriter(str(pdf))
            writer.setResolution(96)
            dimensions=QPageSize(QSizeF(1080,height*.75),QPageSize.Unit.Point)
            writer.setPageLayout(QPageLayout(dimensions,QPageLayout.Orientation.Portrait,QMarginsF()))
            for device in (image,writer):
                painter = QPainter(device)
                if not painter.isActive():
                    raise OSError("Could not open the figure rendering device.")
                try:
                    painter.scale(device.width()/1440,device.height()/height)
                    painter.fillRect(QRect(0,0,1440,height),QColor("white"))
                    painter.setPen(QColor("#172333"))
                    painter.drawText(24,34,f"{run.label} | {source.stem.replace('_', ' ')} | {page}/{len(pages)}")
                    painter.drawText(24,68,str(count).replace("_", " "))
                    metrics = QFontMetrics(painter.font())
                    for index, (_, row) in enumerate(frame.iterrows()):
                        y = 90 + index * 48
                        name = metrics.elidedText(str(row[label]),Qt.TextElideMode.ElideRight,578)
                        painter.drawText(24,y+25,name)
                        width=round(690*float(row[count])/maximum)
                        painter.fillRect(QRect(620,y+7,width,24),QColor("#3269a8"))
                        painter.drawText(628+width,y+25,f"{float(row[count]):g}")
                finally:
                    painter.end()
            del writer
            png=directory/f"frequency-{page:03}.png"
            if not image.save(str(png)) or not pdf.stat().st_size:
                raise OSError(f"Could not save frequency page {page}.")
            for path in (png,pdf):
                manifest["exports"].append({"file":path.name,"sha256":sha256(path)})
        manifest["status"] = "Complete"
    except Exception as error:
        if manifest["exports"]:
            manifest["status"]="Partial"
        manifest["error"] = str(error)
        raise RuntimeError(f"{error} (export log: {directory / 'figure_manifest.json'})") from error
    finally:
        (directory / "figure_manifest.json").write_text(
            json.dumps(manifest, indent=2, default=str) + "\n", encoding="utf-8"
        )
    return directory
