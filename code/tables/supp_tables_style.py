"""Shared Excel styling for the supplementary tables.

Cell Press submission conventions: Arial throughout, a bold title in A1, a wrapped
description in A2, the header row at row 3 and data from row 4, frozen panes.
"""
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter

F = "Arial"
TITLE = Font(name=F, size=12, bold=True)
DESC = Font(name=F, size=10)
HEAD = Font(name=F, size=10, bold=True)
BODY = Font(name=F, size=10)
BODYB = Font(name=F, size=10, bold=True)
SUB = Font(name=F, size=11, bold=True)
THIN = Side(style="thin", color="808080")
HEADFILL = PatternFill("solid", fgColor="E7E6E6")

INT, PCT, THR, RATIO = "#,##0", "0.0%", "0.000", "0.00"

# Header row for the big data tables, which have no formulas and one row per record.
DATA_HEADER_ROW = 3
DATA_FIRST_ROW = 4


def write_title(ws, title, desc, ncol, desc_lines):
    ws.cell(1, 1, title).font = TITLE
    ws.merge_cells(start_row=2, start_column=1, end_row=2, end_column=max(ncol, 2))
    c = ws.cell(2, 1, desc)
    c.font = DESC
    c.alignment = Alignment(wrap_text=True, vertical="top")
    ws.row_dimensions[2].height = 13.5 * desc_lines


def write_header(ws, row, headers, height=42):
    for j, h in enumerate(headers, 1):
        c = ws.cell(row, j, h)
        c.font = HEAD
        c.fill = HEADFILL
        c.alignment = Alignment(wrap_text=True, vertical="bottom",
                                horizontal="center" if j > 1 else "left")
        c.border = Border(bottom=THIN, top=THIN)
    ws.row_dimensions[row].height = height


def put(ws, r, c, v, fmt=None, bold=False, wrap=False):
    cell = ws.cell(r, c, v)
    cell.font = BODYB if bold else BODY
    if fmt:
        cell.number_format = fmt
    if wrap:
        cell.alignment = Alignment(wrap_text=True, vertical="top")
    return cell


def widths(ws, w):
    for j, x in enumerate(w, 1):
        ws.column_dimensions[get_column_letter(j)].width = x


def autosize(ws, df, cap=42, minimum=9):
    """Column widths from the data itself, for the machine-generated data tables."""
    for j, col in enumerate(df.columns, 1):
        sample = df[col].head(400).astype(str)
        longest = max([len(str(col))] + [len(s) for s in sample]) if len(sample) else len(str(col))
        ws.column_dimensions[get_column_letter(j)].width = max(minimum, min(cap, longest + 2))
