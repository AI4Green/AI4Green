import { Button, Heading, HStack, Text, VStack } from "@chakra-ui/react";
import { Breadcrumbs } from "components/core/breadcrumbs";
import { Badge } from "components/core/Badge";
import { InstitutionsTable } from "components/institutions/institutions-table";
import { MEMBERSHIP_STATUS, SITE_ROLES } from "constants";
import { useUser } from "contexts";
import { DefaultContentLayout } from "layouts/default";
import { Link as RouterLink } from "react-router-dom";

/** The institutions the user belongs to or has asked to join, from /me. */
const MyInstitutions = () => {
  const { user } = useUser();
  const memberships = user?.institutions ?? [];

  return (
    <VStack align="stretch" spacing={2}>
      <Heading size="sm">Your institutions</Heading>
      <HStack wrap="wrap" spacing={3}>
        {memberships.map((membership) => (
          <HStack
            key={membership.id}
            as={RouterLink}
            to={`${membership.id}`}
            borderWidth={1}
            borderRadius={6}
            px={3}
            py={2}
            _hover={{ bgColor: "gray.50" }}
          >
            <Text fontSize="sm" fontWeight="medium">
              {membership.name}
            </Text>
            <Badge
              label={
                membership.status === MEMBERSHIP_STATUS.Pending
                  ? "Request sent"
                  : membership.role
              }
              colorScheme={
                membership.status === MEMBERSHIP_STATUS.Pending
                  ? "orange"
                  : "green"
              }
            />
          </HStack>
        ))}
      </HStack>
    </VStack>
  );
};

/**
 * Join or request an institution: the user's own institutions, and a
 * searchable list of the others to ask to join.
 */
export const InstitutionsList = () => {
  const { user } = useUser();
  return (
    <DefaultContentLayout>
      <Breadcrumbs
        items={[{ label: "Home", href: "/" }, { label: "Institutions" }]}
      />
      <HStack justify="space-between">
        <Heading size="md">Institutions</Heading>
        {user?.siteRole === SITE_ROLES.SiteAdmin && (
          <Button as={RouterLink} to="manage" size="sm" colorScheme="blue">
            Manage institutions
          </Button>
        )}
      </HStack>
      <Text fontSize="sm" color="gray.600">
        Everyone belongs to the Default Institution. Join your own institution
        to share COSHH templates and workgroups with colleagues, or request a
        new one if it isn&apos;t listed.
      </Text>
      <MyInstitutions />
      <InstitutionsTable />
    </DefaultContentLayout>
  );
};
