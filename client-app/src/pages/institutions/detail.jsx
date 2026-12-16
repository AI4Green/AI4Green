import {
  Alert,
  AlertIcon,
  Button,
  Divider,
  Heading,
  HStack,
  Link,
  Text,
  VStack,
} from "@chakra-ui/react";
import { useInstitution } from "api";
import { Badge } from "components/core/Badge";
import { Breadcrumbs } from "components/core/breadcrumbs";
import {
  ConfirmRemoval,
  MembersTable,
  PendingRequests,
} from "components/institutions/members";
import { DefaultCoshhTemplate } from "components/institutions/default-coshh-template";
import { InstitutionTransfers } from "components/institutions/transfers";
import { useInstitutionAction } from "components/institutions/use-institution-action";
import {
  WorkgroupRequests,
  WorkgroupsList,
} from "components/institutions/workgroups";
import {
  INSTITUTION_PERMISSIONS,
  INSTITUTION_STATUS,
  MEMBERSHIP_STATUS,
} from "constants";
import { useBackendApi } from "contexts";
import { DefaultContentLayout } from "layouts/default";
import { useState } from "react";
import { useNavigate, useParams } from "react-router-dom";

const STATUS_BADGES = {
  [INSTITUTION_STATUS.Pending]: { label: "Awaiting approval", color: "orange" },
  [INSTITUTION_STATUS.Archived]: { label: "Archived", color: "gray" },
};

/**
 * What the user can do about their own membership: ask to join, see that
 * their request is waiting, or leave (never the Default Institution).
 */
const MembershipActions = ({ institution }) => {
  const { institutions } = useBackendApi();
  const { run, isBusy } = useInstitutionAction(institution.id);
  const navigate = useNavigate();
  const [confirmLeave, setConfirmLeave] = useState(null);
  const membership = institution.myMembership;

  if (institution.status !== INSTITUTION_STATUS.Active) return null;

  if (!membership) {
    return (
      <Button
        size="sm"
        colorScheme="green"
        isLoading={isBusy}
        onClick={() =>
          run(
            () => institutions.join(institution.id),
            `Request sent to the Admins of ${institution.name}.`,
            { refreshProfile: true },
          )
        }
      >
        Request to join
      </Button>
    );
  }
  if (membership.status === MEMBERSHIP_STATUS.Pending) {
    return (
      <Text fontSize="sm" color="gray.600">
        Your request to join is waiting for an Admin.
      </Text>
    );
  }
  if (institution.isDefault) return null;

  return (
    <>
      <Button
        size="sm"
        colorScheme="red"
        variant="outline"
        onClick={() =>
          setConfirmLeave({
            title: "Leave institution",
            description:
              "Leave this institution? You will need an Admin's approval to rejoin.",
            value: institution.name,
            caption: "Leave",
            onConfirm: async () => {
              const left = await run(
                () =>
                  institutions.removeMembership(institution.id, membership.id),
                `You have left ${institution.name}.`,
                { refreshProfile: true },
              );
              setConfirmLeave(null);
              if (left) navigate("..");
            },
          })
        }
      >
        Leave
      </Button>
      <ConfirmRemoval
        target={confirmLeave}
        onClose={() => setConfirmLeave(null)}
        isLoading={isBusy}
      />
    </>
  );
};

/**
 * An institution's page: its details, and for its members its members and
 * workgroups. Its Admins also manage members, requests to join and requests
 * for new workgroups here.
 */
export const InstitutionPage = () => {
  const { institutionId } = useParams();
  const { data: institution } = useInstitution(institutionId);
  const canManage = institution.permissions.includes(
    INSTITUTION_PERMISSIONS.ManageMembers,
  );
  const canApproveWorkgroups = institution.permissions.includes(
    INSTITUTION_PERMISSIONS.ApproveWorkgroups,
  );
  // its Admins, or Site Admins, who also see transfers they can't approve
  const seesTransfers =
    canApproveWorkgroups && institution.status !== INSTITUTION_STATUS.Pending;
  // Site Admins have every permission everywhere, but a workgroup can only be
  // requested in an institution the user belongs to
  const canRequestWorkgroup =
    institution.status === INSTITUTION_STATUS.Active &&
    institution.myMembership?.status === MEMBERSHIP_STATUS.Active &&
    institution.permissions.includes(INSTITUTION_PERMISSIONS.RequestWorkgroup);
  const statusBadge = STATUS_BADGES[institution.status];

  return (
    <DefaultContentLayout>
      <Breadcrumbs
        items={[
          { label: "Home", href: "/" },
          { label: "Institutions", href: "/institutions" },
          { label: institution.name },
        ]}
      />
      <HStack justify="space-between" align="start" wrap="wrap">
        <VStack align="start" spacing={1}>
          <HStack>
            <Heading size="md">{institution.name}</Heading>
            {institution.isDefault && (
              <Badge label="Default" colorScheme="gray" />
            )}
            {statusBadge && (
              <Badge
                label={statusBadge.label}
                colorScheme={statusBadge.color}
              />
            )}
            {institution.myMembership?.status === MEMBERSHIP_STATUS.Active && (
              <Badge
                label={`You: ${institution.myMembership.role}`}
                colorScheme="green"
              />
            )}
          </HStack>
          {institution.description && (
            <Text fontSize="sm">{institution.description}</Text>
          )}
          {institution.contactEmail && (
            <Text fontSize="sm" color="gray.600">
              Contact:{" "}
              <Link href={`mailto:${institution.contactEmail}`}>
                {institution.contactEmail}
              </Link>
            </Text>
          )}
          <Text fontSize="sm" color="gray.600">
            {institution.memberCount} member
            {institution.memberCount === 1 ? "" : "s"}
          </Text>
        </VStack>
        <MembershipActions institution={institution} />
      </HStack>

      {institution.status === INSTITUTION_STATUS.Pending && (
        <Alert status="info">
          <AlertIcon />A Site Admin will review this request. You will be
          notified, and become the institution&apos;s Admin if it is approved.
        </Alert>
      )}
      {institution.isDefault && (
        <Alert status="info">
          <AlertIcon />
          Everyone belongs to the Default Institution. To work with colleagues,
          join or request your own institution.
        </Alert>
      )}

      {canManage && institution.status === INSTITUTION_STATUS.Active && (
        <>
          <Divider />
          <PendingRequests institution={institution} />
        </>
      )}
      {institution.members && (
        <>
          <Divider />
          <MembersTable institution={institution} canManage={canManage} />
        </>
      )}
      {canApproveWorkgroups &&
        institution.status === INSTITUTION_STATUS.Active && (
          <>
            <Divider />
            <WorkgroupRequests institution={institution} />
          </>
        )}
      {seesTransfers && (
        <>
          <Divider />
          <InstitutionTransfers institution={institution} />
        </>
      )}
      {institution.myMembership?.status === MEMBERSHIP_STATUS.Active &&
        institution.status !== INSTITUTION_STATUS.Pending && (
          <>
            <Divider />
            <DefaultCoshhTemplate institution={institution} />
          </>
        )}
      {institution.workgroups && (
        <>
          <Divider />
          <WorkgroupsList
            institution={institution}
            canRequest={canRequestWorkgroup}
            canTransfer={canApproveWorkgroups}
          />
        </>
      )}
    </DefaultContentLayout>
  );
};
