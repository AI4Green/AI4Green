from typing import List

from flask import request
from sources import services
from sources.auxiliary import get_workbooks


def update_workbook_dropdown() -> List[str]:
    """
    When workgroup changes, the workbook dropdown also should change. Some pages support all. Others don't.
    """
    workgroup = services.workgroup.from_request(request.form)
    workbooks = get_workbooks(workgroup) if workgroup is not None else []
    if request.form.get("origin_page") != "export_data":
        workbooks.insert(0, "All")
    return workbooks
