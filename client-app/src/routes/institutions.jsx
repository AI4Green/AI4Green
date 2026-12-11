import { NotFound } from "pages/error";
import { InstitutionPage, InstitutionsList } from "pages/institutions";
import { Route, Routes } from "react-router-dom";

export const Institutions = () => (
  <Routes>
    <Route path="/" element={<InstitutionsList />} />
    <Route path="/:institutionId" element={<InstitutionPage />} />
    <Route path="*" element={<NotFound />} />
  </Routes>
);
