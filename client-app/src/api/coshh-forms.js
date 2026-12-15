import { useBackendApi } from "contexts";
import useSWR from "swr";

export const fetchKeys = {
  coshhFormsList: "templates?template_type=COSHH",
  // the templates a COSHH form in this workgroup may use, its default marked
  coshhFormsForWorkgroup: (workgroupName) =>
    `templates?template_type=COSHH&workgroup=${encodeURIComponent(workgroupName)}`,
  coshhFormsForInstitution: (institutionId) =>
    `templates?template_type=COSHH&institutionId=${encodeURIComponent(institutionId)}`,
  templateScopes: "templates/scopes",
  coshhForm: (coshhFormId) => `templates/${coshhFormId}`,
  sectionTypesList: "templates/section_types",
  coshhInstancesList: "template-instances?instance_type=COSHH",
};

export const getCoshhFormsApi = ({ api }) => ({
  create: ({ values }) =>
    api.post("templates", {
      json: values,
    }),

  edit: ({ values, id }) =>
    api.put(`templates/${id}`, {
      json: values,
    }),

  delete: (id) => api.delete(`templates/${id}`),

  advanceStage: (id, stageName) =>
    api.post(`templates/${id}/advance`, { json: { stageName } }),
});

export const useCoshhFormsList = () => {
  const { apiFetcher } = useBackendApi();

  return useSWR(
    fetchKeys.coshhFormsList,
    async (url) => {
      const data = await apiFetcher(url);
      return data;
    },
    {
      suspense: true,
    },
  );
};

/**
 * The COSHH templates a form may use: in a workgroup (with its institution's
 * default marked), in an institution, or anywhere the user may use them.
 */
export const useCoshhFormsFor = ({ workgroupName, institutionId } = {}) => {
  const { apiFetcher } = useBackendApi();
  const key = workgroupName
    ? fetchKeys.coshhFormsForWorkgroup(workgroupName)
    : institutionId
      ? fetchKeys.coshhFormsForInstitution(institutionId)
      : fetchKeys.coshhFormsList;
  return useSWR(key, apiFetcher, { suspense: true });
};

/**
 * Where the user may create COSHH templates: { institutionId, name } each,
 * with institutionId null for stock templates (Site Admins).
 */
export const useTemplateScopes = () => {
  const { apiFetcher } = useBackendApi();
  return useSWR(fetchKeys.templateScopes, apiFetcher, { suspense: true });
};

export const useCoshhInstanceList = () => {
  const { apiFetcher } = useBackendApi();

  return useSWR(
    fetchKeys.coshhInstancesList,
    async (url) => {
      const data = await apiFetcher(url);
      return data;
    },
    {
      suspense: true,
    },
  );
};

export const useCoshhForm = (coshhFormId) => {
  const { apiFetcher } = useBackendApi();
  return useSWR(
    coshhFormId ? fetchKeys.coshhForm(coshhFormId) : null,
    async (url) => {
      const data = await apiFetcher(url);

      return data;
    },
    { suspense: true },
  );
};

export const useSectionTypesList = () => {
  const { apiFetcher } = useBackendApi();

  return useSWR(
    fetchKeys.sectionTypesList,
    async (url) => {
      const data = await apiFetcher(url);
      return data;
    },
    { suspense: true },
  );
};
