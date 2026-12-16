import { useBackendApi } from "contexts";
import useSWR from "swr";

/*
 * Institutions API (Webapp/sources/blueprints/api/institutions).
 *
 * Anyone can list Active institutions, request a new one and ask to join one.
 * An institution's Admins manage its members and decide requests for new
 * workgroups; the backend enforces every rule
 * and each institution's `permissions` tells the UI which actions to show.
 *
 * Every write sends a JSON body (an empty one where there is nothing to send):
 * the backend refuses anything else, which protects it from cross-site forms.
 */

/**
 * Checks an id is a positive integer before it goes into a URL, so a bad value
 * can't point the request at a different API route.
 * @param {*} id An institution or membership id.
 * @returns {number} The id.
 * @throws {TypeError} If the id isn't a positive integer.
 */
const safeId = (id) => {
  const number = Number(id);
  if (!Number.isInteger(number) || number <= 0) {
    throw new TypeError(`Invalid institution id: ${id}`);
  }
  return number;
};

const institutionPath = (institutionId) =>
  `institutions/${safeId(institutionId)}`;

const membershipPath = (institutionId, membershipId) =>
  `${institutionPath(institutionId)}/memberships/${safeId(membershipId)}`;

export const institutionFetchKeys = {
  institutionsList: "institutions/",
  // every institution with Site Admin details, for managing them
  allInstitutions: "institutions/?status=ALL",
  institution: (institutionId) => institutionPath(institutionId),
  pendingMemberships: (institutionId) =>
    `${institutionPath(institutionId)}/memberships?status=PENDING`,
  workgroupRequests: (institutionId) =>
    `${institutionPath(institutionId)}/workgroup-requests`,
  // pending transfers into or out of an institution, for its Admins
  institutionTransfers: (institutionId) =>
    `workgroup-transfers/?institutionId=${safeId(institutionId)}`,
  // a workgroup, its institution and its transfers
  workgroupTransfers: (workgroupId) =>
    `workgroup-transfers/workgroups/${safeId(workgroupId)}`,
};

const transferPath = (transferId) =>
  `workgroup-transfers/${safeId(transferId)}`;

const workgroupRequestPath = (institutionId, requestId) =>
  `${institutionFetchKeys.workgroupRequests(institutionId)}/${safeId(requestId)}`;

export const getInstitutionsApi = ({ api }) => ({
  /** Requests a new institution: { name, description, contactEmail }. */
  request: (values) => api.post("institutions/", { json: values }).json(),

  /** Changes an institution's description or contact email. */
  update: (institutionId, values) =>
    api.patch(institutionPath(institutionId), { json: values }).json(),

  /** Asks to join an institution. */
  join: (institutionId) =>
    api
      .post(`${institutionPath(institutionId)}/memberships`, { json: {} })
      .json(),

  approveMembership: (institutionId, membershipId) =>
    api
      .post(`${membershipPath(institutionId, membershipId)}/approve`, {
        json: {},
      })
      .json(),

  denyMembership: (institutionId, membershipId) =>
    api
      .post(`${membershipPath(institutionId, membershipId)}/deny`, { json: {} })
      .json(),

  /** Changes a member's role, e.g. "H&S Admin". */
  setRole: (institutionId, membershipId, role) =>
    api
      .patch(membershipPath(institutionId, membershipId), { json: { role } })
      .json(),

  /** Removes a member, or leaves the institution when it is your membership. */
  removeMembership: (institutionId, membershipId) =>
    api.delete(membershipPath(institutionId, membershipId)).json(),

  /** Sets the COSHH template the institution's forms start from, or null. */
  setDefaultCoshhTemplate: (institutionId, templateId) =>
    api
      .put(`${institutionPath(institutionId)}/default-coshh-template`, {
        json: { templateId },
      })
      .json(),

  /** Site Admins: approves a Pending institution; its requester is its Admin. */
  approve: (institutionId) =>
    api.post(`${institutionPath(institutionId)}/approve`, { json: {} }).json(),

  /** Site Admins: denies a Pending institution, which is deleted. */
  deny: (institutionId) =>
    api.post(`${institutionPath(institutionId)}/deny`, { json: {} }).json(),

  /** Site Admins: archives an institution, which makes it read-only. */
  archive: (institutionId) =>
    api.post(`${institutionPath(institutionId)}/archive`, { json: {} }).json(),

  /** Site Admins: deletes an institution that holds nothing. */
  remove: (institutionId) => api.delete(institutionPath(institutionId)).json(),

  /** Site Admins: makes the user with this email an Admin of the institution. */
  assignAdmin: (institutionId, email) =>
    api
      .post(`${institutionPath(institutionId)}/admins`, { json: { email } })
      .json(),

  /** Approves a request for a new workgroup, so it can be used. */
  approveWorkgroupRequest: (institutionId, requestId) =>
    api
      .post(`${workgroupRequestPath(institutionId, requestId)}/approve`, {
        json: {},
      })
      .json(),

  /** Denies a request for a new workgroup, which deletes the workgroup. */
  denyWorkgroupRequest: (institutionId, requestId) =>
    api
      .post(`${workgroupRequestPath(institutionId, requestId)}/deny`, {
        json: {},
      })
      .json(),

  /**
   * Starts moving a workgroup to another institution. The user's approval is
   * given for each party they belong to.
   */
  startTransfer: (workgroupId, toInstitutionId) =>
    api
      .post("workgroup-transfers/", {
        json: {
          workgroupId: safeId(workgroupId),
          toInstitutionId: safeId(toInstitutionId),
        },
      })
      .json(),

  /** Approves a transfer; the last approval moves the workgroup. */
  approveTransfer: (transferId) =>
    api.post(`${transferPath(transferId)}/approve`, { json: {} }).json(),

  /** Denies a transfer, which ends it. */
  denyTransfer: (transferId) =>
    api.post(`${transferPath(transferId)}/deny`, { json: {} }).json(),
});

/** Active institutions, plus the user's own Pending requests. */
export const useInstitutionsList = () => {
  const { apiFetcher } = useBackendApi();
  return useSWR(institutionFetchKeys.institutionsList, apiFetcher, {
    suspense: true,
  });
};

/** Every institution, with counts, Admins and requesters, for Site Admins. */
export const useAllInstitutions = () => {
  const { apiFetcher } = useBackendApi();
  return useSWR(institutionFetchKeys.allInstitutions, apiFetcher, {
    suspense: true,
  });
};

/** One institution; members and workgroups are included for its members. */
export const useInstitution = (institutionId) => {
  const { apiFetcher } = useBackendApi();
  return useSWR(
    institutionId ? institutionFetchKeys.institution(institutionId) : null,
    apiFetcher,
    { suspense: true },
  );
};

/**
 * Requests to join an institution, for its Admins. Pass `enabled` false for
 * anyone else: the backend would refuse them.
 */
export const usePendingMemberships = (institutionId, enabled) => {
  const { apiFetcher } = useBackendApi();
  return useSWR(
    enabled ? institutionFetchKeys.pendingMemberships(institutionId) : null,
    apiFetcher,
    { suspense: true },
  );
};

/**
 * Requests for new workgroups in an institution, for those who approve them.
 * Pass `enabled` false for anyone else: the backend would refuse them.
 */
export const useWorkgroupRequests = (institutionId, enabled) => {
  const { apiFetcher } = useBackendApi();
  return useSWR(
    enabled ? institutionFetchKeys.workgroupRequests(institutionId) : null,
    apiFetcher,
    { suspense: true },
  );
};

/**
 * Pending transfers into or out of an institution, for its Admins. Pass
 * `enabled` false for anyone else: the backend would refuse them.
 */
export const useInstitutionTransfers = (institutionId, enabled) => {
  const { apiFetcher } = useBackendApi();
  return useSWR(
    enabled ? institutionFetchKeys.institutionTransfers(institutionId) : null,
    apiFetcher,
    { suspense: true },
  );
};

/** A workgroup, the institution it belongs to, and its transfers. */
export const useWorkgroupTransfers = (workgroupId) => {
  const { apiFetcher } = useBackendApi();
  return useSWR(
    institutionFetchKeys.workgroupTransfers(workgroupId),
    apiFetcher,
    { suspense: true },
  );
};

/**
 * The message the backend gave for a refused request, or a fallback.
 * @param {*} error An error thrown by ky.
 * @param {string} fallback Text to show if the backend gave none.
 * @returns {Promise<string>} The message.
 */
export const errorMessage = async (
  error,
  fallback = "Something went wrong.",
) => {
  try {
    const body = await error?.response?.json();
    return body?.message || fallback;
  } catch {
    return fallback;
  }
};
