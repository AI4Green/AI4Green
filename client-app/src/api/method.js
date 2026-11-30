import { useBackendApi } from "contexts";
import useSWR from "swr";

/*
 * Reaction methods API (Webapp/sources/blueprints/api/methods), used by the
 * method card on the reaction page: the reaction's setup, conditions and order
 * of addition, following the Open Reaction Database schema.
 *
 * Workbook members can read; only the reaction's creator can change the method,
 * and only until the reaction is locked (the backend returns 403 otherwise, and
 * `canEdit` in the method response tells the UI). Every write sends a JSON body,
 * which a cross-site HTML form can't, so the backend refuses anything else.
 *
 * Every write resolves to the whole method, the same shape as `useReactionMethod`,
 * so the card can put it straight into the SWR cache.
 */

/** Builds the base path for one reaction, encoding each name for the URL. */
const reactionPath = ({ workgroup, workbook, reaction }) =>
  `methods/${encodeURIComponent(workgroup)}/${encodeURIComponent(
    workbook,
  )}/${encodeURIComponent(reaction)}`;

/** Builds the path for a workbook's method templates. */
const templatesPath = ({ workgroup, workbook }) =>
  `methods/${encodeURIComponent(workgroup)}/${encodeURIComponent(
    workbook,
  )}/templates`;

/**
 * Checks an id is a positive integer before it goes into a URL, so a bad value
 * can't point the request at a different API route.
 * @param {*} id An addition or template id.
 * @returns {number} The id.
 * @throws {TypeError} If the id isn't a positive integer.
 */
const safeId = (id) => {
  if (!Number.isInteger(id) || id <= 0) {
    throw new TypeError(`Invalid method id: ${id}`);
  }
  return id;
};

export const methodFetchKeys = {
  options: "methods/options",
  method: (reactionNames) => reactionPath(reactionNames),
  procedureText: (reactionNames) =>
    `${reactionPath(reactionNames)}/procedure-text`,
  templates: (workbookNames) => templatesPath(workbookNames),
};

/**
 * Method write actions, added to the backend API context as `methods`.
 * `reactionNames` is `{ workgroup, workbook, reaction }` (the reaction code).
 */
export const getMethodApi = ({ api }) => ({
  /**
   * Save setup and condition values. Only the keys sent are changed; send
   * `null` to clear one.
   */
  updateSetup: (reactionNames, { setup, conditions }) =>
    api
      .put(`${reactionPath(reactionNames)}/setup`, {
        json: { setup, conditions },
      })
      .json(),

  /**
   * Add reaction table components (`[{ role, key }]`) to the end of the order
   * of addition, as one addition.
   */
  addAddition: (reactionNames, components) =>
    api
      .post(`${reactionPath(reactionNames)}/additions`, {
        json: { components },
      })
      .json(),

  /** Save an addition's values. Only the keys sent are changed. */
  updateAddition: (reactionNames, additionId, values) =>
    api
      .put(`${reactionPath(reactionNames)}/additions/${safeId(additionId)}`, {
        json: values,
      })
      .json(),

  /** Put the additions in a new order (every addition id, in order). */
  reorderAdditions: (reactionNames, additionIds) =>
    api
      .put(`${reactionPath(reactionNames)}/additions/order`, {
        json: { additionIds: additionIds.map(safeId) },
      })
      .json(),

  deleteAddition: (reactionNames, additionId) =>
    api
      .delete(`${reactionPath(reactionNames)}/additions/${safeId(additionId)}`)
      .json(),

  /**
   * Replace the method with a workbook template's. Resolves to the method plus
   * `skipped`: names of template components this reaction table doesn't have.
   */
  applyTemplate: (reactionNames, templateId) =>
    api
      .post(`${reactionPath(reactionNames)}/apply-template`, {
        json: { templateId: safeId(templateId) },
      })
      .json(),

  /** Save the method as a workbook template. */
  saveAsTemplate: (reactionNames, { name, description }) =>
    api
      .post(`${reactionPath(reactionNames)}/templates`, {
        json: { name, description },
      })
      .json(),

  /** Delete a template (only its creator can). */
  deleteTemplate: (workbookNames, templateId) =>
    api.delete(`${templatesPath(workbookNames)}/${safeId(templateId)}`),
});

/**
 * Get the choices for the method's dropdowns: name -> `[{ value, label }]`
 * (vesselType, vesselMaterial, vesselPreparation, vesselAttachment,
 * environment, temperatureControl, pressureControl, atmosphere, stirringMethod,
 * stirringRate, additionForm, additionSpeed, additionDevice).
 */
export const useMethodOptions = () => {
  const { apiFetcher } = useBackendApi();
  return useSWR(methodFetchKeys.options, apiFetcher, {
    revalidateOnFocus: false,
  });
};

/**
 * Get a reaction's method: `{ canEdit, method: { setup, conditions },
 * additions, components }`. `components` are the reaction table's reactants,
 * reagents and solvents with their amounts; each addition's components carry
 * the same amounts, and `inTable: false` if they've left the table.
 * @param {{ workgroup: string, workbook: string, reaction: string }} reactionNames
 */
export const useReactionMethod = (reactionNames) => {
  const { apiFetcher } = useBackendApi();
  return useSWR(methodFetchKeys.method(reactionNames), apiFetcher, {
    revalidateOnFocus: false,
  });
};

/**
 * Get the method written out as procedure text: `{ text }`.
 * @param {{ workgroup: string, workbook: string, reaction: string }} reactionNames
 */
export const useMethodProcedureText = (reactionNames) => {
  const { apiFetcher } = useBackendApi();
  return useSWR(methodFetchKeys.procedureText(reactionNames), apiFetcher, {
    revalidateOnFocus: false,
  });
};

/**
 * Get a workbook's method templates. Each has `id`, `name`, `description`,
 * `setupConditions`, `additions`, `creator` and `canDelete`.
 * @param {{ workgroup: string, workbook: string }} workbookNames
 */
export const useMethodTemplates = (workbookNames) => {
  const { apiFetcher } = useBackendApi();
  return useSWR(methodFetchKeys.templates(workbookNames), apiFetcher, {
    revalidateOnFocus: false,
  });
};
