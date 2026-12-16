export const SITE_ROLES = {
  // site-wide role names returned as `siteRole` by /api/users/me (SiteRole).
  // H&S Admin is an institution role (INSTITUTION_ROLES), not a site role.
  SiteAdmin: "Site Admin",
  Standard: "Standard",
  // from the ported feedback components, which check user.roles; /me has no
  // such list, so they never match yet
  Instructor: "Instructor",
};
