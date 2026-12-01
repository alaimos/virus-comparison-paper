"""Minimal helpers to write formatted Excel workbooks with a README sheet."""
import numpy as np
from openpyxl.styles import Font, Alignment, PatternFill
from openpyxl.utils import get_column_letter

HDR = PatternFill("solid", fgColor="DDE4EE")


def readme(wb, title, lines):
    ws = wb.active
    ws.title = "README"
    ws["A1"] = title
    ws["A1"].font = Font(bold=True, size=13)
    r = 3
    for l in lines:
        if isinstance(l, tuple):
            ws.cell(r, 1, l[0]).font = Font(bold=True)
            ws.cell(r, 2, l[1]).alignment = Alignment(wrap_text=True, vertical="top")
            ws.cell(r, 1).alignment = Alignment(vertical="top")
        else:
            ws.cell(r, 1, l).alignment = Alignment(wrap_text=True, vertical="top")
            if l:
                ws.merge_cells(start_row=r, start_column=1, end_row=r, end_column=2)
        r += 1
    ws.column_dimensions["A"].width = 34
    ws.column_dimensions["B"].width = 110


def sheet(wb, name, df, widths=None, fmt=None):
    ws = wb.create_sheet(name)
    cols = list(df.columns)
    for j, c in enumerate(cols, 1):
        cell = ws.cell(1, j, c)
        cell.font = Font(bold=True)
        cell.fill = HDR
        cell.alignment = Alignment(wrap_text=True, vertical="center")
    for row in df.itertuples(index=False):
        ws.append([None if (isinstance(x, float) and np.isnan(x)) else (x.item() if hasattr(x, "item") else x) for x in row])
    ws.freeze_panes = "C2" if len(cols) > 3 else "A2"
    ws.auto_filter.ref = ws.dimensions
    for j, c in enumerate(cols, 1):
        w = (widths or {}).get(c, min(max(12, len(str(c)) * 0.9), 45))
        if c in ("Node name", "Pathway name", "Name"):
            w = 40
        ws.column_dimensions[get_column_letter(j)].width = w
        if fmt and c in fmt:
            for i in range(2, len(df) + 2):
                ws.cell(i, j).number_format = fmt[c]
    ws.row_dimensions[1].height = 32
    return ws
