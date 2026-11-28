import pandas
import pathlib

def read_spreadsheet(path: pathlib.Path, header: int = 0, sheetname: int|str = 0) -> pandas.DataFrame:
    match path.suffix:
        case ".xlsx":
            return pandas.read_excel(path, header=header, sheet_name=sheetname)
        case ".csv":
            if sheetname != 0:
                raise RuntimeError(f"CSV format does not support sheetnames, you set sheetname={sheetname}")
            return pandas.read_csv(path, header=header)
        case _:
            raise RuntimeError(f"Unsupported spreadsheet format: {path.suffix}")