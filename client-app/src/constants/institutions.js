// Institution roles as /api/institutions and /api/users/me return them
// (InstitutionRole values). Each role includes the ones before it.
export const INSTITUTION_ROLES = {
  Member: "Member",
  HsAdmin: "H&S Admin",
  Admin: "Admin",
};

export const MEMBERSHIP_STATUS = {
  Pending: "PENDING",
  Active: "ACTIVE",
};

export const INSTITUTION_STATUS = {
  Pending: "PENDING",
  Active: "ACTIVE",
  Archived: "ARCHIVED",
};

// What the user may do in an institution: its `permissions`
// (services.institutions.InstitutionPermission values)
export const INSTITUTION_PERMISSIONS = {
  ViewMembers: "ViewMembers",
  RequestWorkgroup: "RequestWorkgroup",
  ManageTemplates: "ManageTemplates",
  EditDetails: "EditDetails",
  ManageMembers: "ManageMembers",
  ApproveWorkgroups: "ApproveWorkgroups",
};

// A workgroup transfer's status (models.TransferStatus values)
export const TRANSFER_STATUS = {
  Pending: "PENDING",
  Completed: "COMPLETED",
  Denied: "DENIED",
};
