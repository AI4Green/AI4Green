import { NotFound } from "pages/error";
import { WorkgroupTransferPage } from "pages/workgroups";
import { Route, Routes } from "react-router-dom";

export const Workgroups = () => (
  <Routes>
    <Route path="/:workgroupId/transfer" element={<WorkgroupTransferPage />} />
    <Route path="*" element={<NotFound />} />
  </Routes>
);
