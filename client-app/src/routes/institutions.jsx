import { NotFound } from "pages/error";
import {
  InstitutionPage,
  InstitutionsList,
  ManageInstitutions,
} from "pages/institutions";
import { Route, Routes } from "react-router-dom";

export const Institutions = () => (
  <Routes>
    <Route path="/" element={<InstitutionsList />} />
    {/* before /:institutionId, which would otherwise take "manage" */}
    <Route path="/manage" element={<ManageInstitutions />} />
    <Route path="/:institutionId" element={<InstitutionPage />} />
    <Route path="*" element={<NotFound />} />
  </Routes>
);
