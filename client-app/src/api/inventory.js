import { useBackendApi } from "contexts";
import useSWR from "swr";

/*
 * Inventory API (Webapp/sources/blueprints/api/inventory).
 *
 * Any workgroup member can read; only principal investigators and senior
 * researchers can write (the backend returns 403 otherwise, and the inventory
 * payload's `permissions.canEdit` tells the UI which actions to show).
 *
 * Every write sends a JSON body. A cross-site HTML form can't, and app-wide
 * CSRF tokens are currently disabled, so the backend rejects anything that
 * isn't `application/json`. The CSV import is the exception: see
 * IMPORT_HEADERS.
 */

/*
 * The CSV import has to send a multipart file upload, which a cross-site form
 * could also send, so it carries this header instead; the backend refuses
 * import requests without it.
 */
const IMPORT_HEADERS = { "X-AI4Green-Request": "inventory-import" };

/**
 * Builds the multipart body for a CSV import.
 * @param {File} file The CSV file.
 * @param {number | null} workbookId The workbook for new novel compounds.
 * @returns {FormData} The body.
 */
const importBody = (file, workbookId) => {
  const body = new FormData();
  body.append("file", file);
  if (workbookId) body.append("workbookId", String(workbookId));
  return body;
};

/** Builds the base path for a workgroup's inventory. */
const workgroupPath = (workgroupId) => `inventory/${safeId(workgroupId)}`;

/**
 * Checks an id is a positive integer before it goes into a URL, so a bad value
 * (e.g. "../users") can't point the request at a different API route.
 * @param {*} id A workgroup, item or location id.
 * @returns {number} The id.
 * @throws {TypeError} If the id isn't a positive integer.
 */
const safeId = (id) => {
  if (!Number.isInteger(id) || id <= 0) {
    throw new TypeError(`Invalid inventory id: ${id}`);
  }
  return id;
};

/** Builds the path for one of a workgroup's containers. */
const itemPath = (workgroupId, itemId) =>
  `${workgroupPath(workgroupId)}/items/${safeId(itemId)}`;

/** Builds the path for one of a workgroup's locations. */
const locationPath = (workgroupId, locationId) =>
  `${workgroupPath(workgroupId)}/locations/${safeId(locationId)}`;

/**
 * Builds the URL of a structure drawing for an <img>. The image is loaded by
 * the browser rather than through ky, so the URL includes the /api/ prefix.
 * @param {number} workgroupId The workgroup name.
 * @param {number} workgroupCompoundId The WorkgroupCompound id.
 * @returns {string} The image URL.
 */
export const structureImageUrl = (workgroupId, workgroupCompoundId) =>
  `/api/${workgroupPath(workgroupId)}/compounds/${safeId(
    workgroupCompoundId,
  )}/structure.svg`;

export const fetchKeys = {
  workgroup: (workgroupId) => workgroupPath(workgroupId),
  itemHistory: (workgroupId, itemId) =>
    `${itemPath(workgroupId, itemId)}/history`,
  chemInventoryConnection: (workgroupId) =>
    `${workgroupPath(workgroupId)}/cheminventory/connection`,
};

/**
 * Inventory write actions, added to the backend API context as `inventory`.
 * Every call is scoped to a workgroup, which the backend checks membership of.
 * Quantities are always in the container's own unit.
 */
export const getInventoryApi = ({ api }) => ({
  /**
   * Look up a compound by name or CAS number, in the compound database and the
   * novel compounds of the workgroup's workbooks. Read-only. Resolves to one of:
   * - `{ status: "found", compound }`
   * - `{ status: "cas_not_found", cas }`: a CAS number with no match
   * - `{ status: "not_found", suggestions }`: a name with no exact match, and
   *   up to a few similar compound names
   * `compound` is `{ source: "compound" | "novel", id, name, cas, hazards,
   * hazardStatements, workbook, workgroupCompoundId }`; `hazardStatements`
   * maps each H-code to its statement, `workbook` is set for novel compounds
   * and `workgroupCompoundId` when the workgroup already holds the compound.
   */
  lookupCompound: (workgroupId, query) =>
    api
      .get(`${workgroupPath(workgroupId)}/compounds/lookup`, {
        searchParams: { query },
      })
      .json(),

  /**
   * Download the inventory for an external audit: a zip of containers.csv,
   * ledger.csv and a README. Only principal investigators and senior
   * researchers can export (403 otherwise).
   * @param {number} workgroupId The workgroup.
   * @param {{ includeArchived: boolean }} options Whether containers.csv also
   *   lists disposed and archived containers. The ledger always covers them.
   * @returns {Promise<Response>} The response, so the caller can read the
   *   zip and its file name.
   */
  exportInventory: (workgroupId, { includeArchived }) =>
    api.get(`${workgroupPath(workgroupId)}/export`, {
      searchParams: { includeArchived: String(Boolean(includeArchived)) },
    }),

  /**
   * Find the workgroup's compounds matching a drawn structure. Read-only; it's
   * a POST because a structure can be too long for a URL.
   * @param {number} workgroupId The workgroup.
   * @param {{ smiles: string, mode: "exact" | "substructure" }} query The
   *   structure from the sketcher and how to match it.
   * @returns {Promise<{ workgroupCompoundIds: number[] }>} The matching
   *   compounds' ids, as in the inventory payload's `compounds[].id`.
   */
  structureSearch: (workgroupId, { smiles, mode }) =>
    api
      .post(`${workgroupPath(workgroupId)}/structure-search`, {
        json: { smiles, mode },
      })
      .json(),

  /**
   * Add a novel compound to one of the workgroup's workbooks, as the reaction
   * table does. Resolves to the new compound, in the same shape as a lookup.
   */
  addNovelCompound: (workgroupId, values) =>
    api
      .post(`${workgroupPath(workgroupId)}/novel-compounds`, { json: values })
      .json(),

  /**
   * Add a container. Pass `workgroupCompoundId` for a compound the workgroup
   * already holds, or `compound: { source, id }` from a lookup to start
   * holding a new one.
   */
  addItem: (workgroupId, values) =>
    api.post(`${workgroupPath(workgroupId)}/items`, { json: values }),

  /** Set a container's measured quantity; the backend records the difference. */
  adjustItem: (workgroupId, itemId, { quantity, notes }) =>
    api.post(`${itemPath(workgroupId, itemId)}/adjust`, {
      json: { quantity, notes },
    }),

  moveItem: (workgroupId, itemId, { locationId }) =>
    api.post(`${itemPath(workgroupId, itemId)}/move`, {
      json: { locationId },
    }),

  /** Dispose of a container: empties it and archives it. */
  disposeItem: (workgroupId, itemId, { notes }) =>
    api.post(`${itemPath(workgroupId, itemId)}/dispose`, {
      json: { notes },
    }),

  addLocation: (workgroupId, { name, description }) =>
    api.post(`${workgroupPath(workgroupId)}/locations`, {
      json: { name, description },
    }),

  editLocation: (workgroupId, locationId, { name, description }) =>
    api.put(locationPath(workgroupId, locationId), {
      json: { name, description },
    }),

  setLocationArchived: (workgroupId, locationId, isArchived) =>
    api.patch(locationPath(workgroupId, locationId), {
      json: { isArchived },
    }),

  /**
   * Check a CSV import without saving it. Resolves to `{ saved: false, rows,
   * summary }`: each row has `row` (its spreadsheet row number), `name`,
   * `compound`, `compoundStatus` ("existing" | "new_novel"), `location`,
   * `locationStatus` ("existing" | "new"), `quantity`, `unit`, `error` and
   * `warnings`; `summary` has `rowCount`, `errorCount`, `newLocationCount`
   * and `newCompoundCount`. A problem with the file itself is a 400 with a
   * `message`.
   * @param {number} workgroupId The workgroup id
   * @param {File} file The CSV file
   * @param {number | null} workbookId The workbook for new novel compounds
   */
  previewImport: (workgroupId, file, workbookId) =>
    api
      .post(`${workgroupPath(workgroupId)}/import/preview`, {
        body: importBody(file, workbookId),
        headers: IMPORT_HEADERS,
      })
      .json(),

  /**
   * Import a CSV file. Saves everything or nothing: if any row is invalid the
   * request fails with a 400 whose body is the same as a preview's.
   * @param {number} workgroupId The workgroup id
   * @param {File} file The CSV file
   * @param {number | null} workbookId The workbook for new novel compounds
   */
  importInventory: (workgroupId, file, workbookId) =>
    api
      .post(`${workgroupPath(workgroupId)}/import`, {
        body: importBody(file, workbookId),
        headers: IMPORT_HEADERS,
      })
      .json(),

  /**
   * Connect ChemInventory with an API token, or replace the token. The backend
   * checks it with ChemInventory before saving, and never sends it back.
   * The token goes in the JSON body only, never in a URL, so it isn't logged.
   * Resolves to the new connection status.
   */
  saveChemInventoryConnection: (workgroupId, token) =>
    api
      .put(fetchKeys.chemInventoryConnection(workgroupId), {
        json: { token },
      })
      .json(),

  /** Disconnect ChemInventory, deleting the stored token. */
  deleteChemInventoryConnection: (workgroupId) =>
    api.delete(fetchKeys.chemInventoryConnection(workgroupId)),

  /**
   * Search the workgroup's ChemInventory by CAS number or name. Resolves to
   * `{ type, query, locations, containerCount, truncated }`, where each
   * location has `id`, `name` and the matching `containers`.
   * @param {number} workgroupId The workgroup id
   * @param {"cas" | "name"} type What to search by
   * @param {string} query The CAS number or name
   */
  searchChemInventory: (workgroupId, type, query) =>
    api
      .post(`${workgroupPath(workgroupId)}/cheminventory/search`, {
        json: { type, query },
      })
      .json(),
});

/**
 * Get a workgroup's inventory: its storage locations and the compounds it
 * holds, each with its containers under `items`.
 * @param {number} workgroupId The workgroup id
 * @returns
 */
export const useWorkgroupInventory = (workgroupId) => {
  const { apiFetcher } = useBackendApi();

  return useSWR(
    workgroupId ? fetchKeys.workgroup(workgroupId) : null,
    async (url) => {
      const data = await apiFetcher(url);
      return data;
    },
    { suspense: true },
  );
};

/**
 * Get a container's ledger: every quantity change, oldest first. Doesn't use
 * suspense, so the history drawer can show its own loading and error states.
 * @param {number} workgroupId The workgroup id
 * @param {number | null} itemId The container id, or null to skip fetching
 * @returns
 */
export const useItemHistory = (workgroupId, itemId) => {
  const { apiFetcher } = useBackendApi();

  return useSWR(
    workgroupId && itemId ? fetchKeys.itemHistory(workgroupId, itemId) : null,
    apiFetcher,
    // the drawer shows the error; retrying in the background won't fix a 4xx
    { shouldRetryOnError: false },
  );
};

/**
 * Get whether a workgroup has connected ChemInventory: `{ available,
 * configured, canManage, tokenHint, cheminventoryUser, inventoryName,
 * connectedBy, connectedAt }`. Never includes the token.
 * @param {number} workgroupId The workgroup id
 * @returns
 */
export const useChemInventoryConnection = (workgroupId) => {
  const { apiFetcher } = useBackendApi();

  return useSWR(
    workgroupId ? fetchKeys.chemInventoryConnection(workgroupId) : null,
    apiFetcher,
    { shouldRetryOnError: false },
  );
};
