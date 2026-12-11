import {
  Button,
  Heading,
  HStack,
  ListItem,
  Select,
  Table,
  TableContainer,
  Tbody,
  Td,
  Text,
  Th,
  Thead,
  Tr,
  UnorderedList,
  VStack,
} from "@chakra-ui/react";
import { usePendingMemberships } from "api";
import { Badge } from "components/core/Badge";
import { Modal } from "components/core/modal";
import { INSTITUTION_ROLES } from "constants";
import { useBackendApi } from "contexts";
import { ConfirmationModal } from "layouts/default";
import { useState } from "react";
import { useInstitutionAction } from "./use-institution-action";

/**
 * Asks before removing someone from an institution (or leaving it).
 *
 * @param {object} props
 * @param {object|null} props.target `{ title, description, value, caption,
 *   onConfirm }`, or null when closed.
 * @param {Function} props.onClose Called to close it.
 * @param {boolean} props.isLoading Whether the action is running.
 */
export const ConfirmRemoval = ({ target, onClose, isLoading }) => (
  <Modal
    title={target?.title}
    body={
      target && (
        <ConfirmationModal
          content={{ description: target.description, value: target.value }}
        />
      )
    }
    isOpen={!!target}
    onClose={onClose}
    onAction={() => target?.onConfirm()}
    actionBtnCaption={target?.caption}
    actionBtnColorScheme="red"
    isLoading={isLoading}
  />
);

/**
 * An institution's Active members. Admins also see emails and can change
 * roles and remove members; the backend refuses to remove or demote the last
 * Admin and says so.
 *
 * @param {object} props
 * @param {object} props.institution The institution, with `members`.
 * @param {boolean} props.canManage Whether the user manages its members.
 */
export const MembersTable = ({ institution, canManage }) => {
  const { institutions } = useBackendApi();
  const { run, isBusy } = useInstitutionAction(institution.id);
  const [removal, setRemoval] = useState(null);
  const myMembershipId = institution.myMembership?.id;

  const setRole = (member, role) =>
    run(
      () => institutions.setRole(institution.id, member.id, role),
      `${member.fullName} is now ${role}.`,
      { refreshProfile: member.id === myMembershipId },
    );

  const askToRemove = (member) =>
    setRemoval({
      title: "Remove member",
      description: `Remove this person from ${institution.name}? They can ask to join again.`,
      value: member.fullName,
      caption: "Remove",
      onConfirm: async () => {
        await run(
          () => institutions.removeMembership(institution.id, member.id),
          `${member.fullName} has been removed.`,
        );
        setRemoval(null);
      },
    });

  return (
    <VStack align="stretch" spacing={2}>
      <Heading size="sm">Members ({institution.members.length})</Heading>
      <TableContainer borderRadius={4} borderWidth={1}>
        <Table size="sm" aria-label="Members">
          <Thead bgColor="gray.50">
            <Tr>
              <Th textTransform="none">Name</Th>
              {canManage && <Th textTransform="none">Email</Th>}
              <Th textTransform="none">Role</Th>
              {canManage && <Th />}
            </Tr>
          </Thead>
          <Tbody>
            {institution.members.map((member) => (
              <Tr key={member.id}>
                <Td>{member.fullName}</Td>
                {canManage && <Td>{member.email}</Td>}
                <Td>
                  {canManage && !institution.isDefault ? (
                    <Select
                      size="sm"
                      maxW="xs"
                      value={member.role}
                      isDisabled={isBusy}
                      aria-label={`Role of ${member.fullName}`}
                      onChange={(e) => setRole(member, e.target.value)}
                    >
                      {Object.values(INSTITUTION_ROLES).map((role) => (
                        <option key={role} value={role}>
                          {role}
                        </option>
                      ))}
                    </Select>
                  ) : (
                    member.role
                  )}
                </Td>
                {canManage && (
                  <Td textAlign="right">
                    {!institution.isDefault && member.id !== myMembershipId && (
                      <Button
                        size="xs"
                        colorScheme="red"
                        variant="ghost"
                        aria-label={`Remove ${member.fullName}`}
                        onClick={() => askToRemove(member)}
                      >
                        Remove
                      </Button>
                    )}
                  </Td>
                )}
              </Tr>
            ))}
          </Tbody>
        </Table>
      </TableContainer>
      <ConfirmRemoval
        target={removal}
        onClose={() => setRemoval(null)}
        isLoading={isBusy}
      />
    </VStack>
  );
};

/**
 * Requests to join an institution, for its Admins to approve or deny.
 *
 * @param {object} props
 * @param {object} props.institution The institution.
 */
export const PendingRequests = ({ institution }) => {
  const { institutions } = useBackendApi();
  const { data: requests } = usePendingMemberships(institution.id, true);
  const { run, isBusy } = useInstitutionAction(institution.id);

  return (
    <VStack align="stretch" spacing={2}>
      <Heading size="sm">Requests to join ({requests.length})</Heading>
      {requests.length === 0 ? (
        <Text fontSize="sm" color="gray.600">
          No one is waiting to join.
        </Text>
      ) : (
        <TableContainer borderRadius={4} borderWidth={1}>
          <Table size="sm" aria-label="Requests to join">
            <Thead bgColor="gray.50">
              <Tr>
                <Th textTransform="none">Name</Th>
                <Th textTransform="none">Email</Th>
                <Th textTransform="none">Requested</Th>
                <Th />
              </Tr>
            </Thead>
            <Tbody>
              {requests.map((request) => (
                <Tr key={request.id}>
                  <Td>{request.fullName}</Td>
                  <Td>{request.email}</Td>
                  <Td>{new Date(request.createdAt).toLocaleDateString()}</Td>
                  <Td textAlign="right">
                    <HStack justify="flex-end">
                      <Button
                        size="xs"
                        colorScheme="green"
                        isDisabled={isBusy}
                        aria-label={`Approve ${request.fullName}`}
                        onClick={() =>
                          run(
                            () =>
                              institutions.approveMembership(
                                institution.id,
                                request.id,
                              ),
                            `${request.fullName} has joined ${institution.name}.`,
                          )
                        }
                      >
                        Approve
                      </Button>
                      <Button
                        size="xs"
                        colorScheme="red"
                        variant="outline"
                        isDisabled={isBusy}
                        aria-label={`Deny ${request.fullName}`}
                        onClick={() =>
                          run(
                            () =>
                              institutions.denyMembership(
                                institution.id,
                                request.id,
                              ),
                            `${request.fullName}'s request has been denied.`,
                          )
                        }
                      >
                        Deny
                      </Button>
                    </HStack>
                  </Td>
                </Tr>
              ))}
            </Tbody>
          </Table>
        </TableContainer>
      )}
    </VStack>
  );
};

/**
 * An institution's workgroups.
 *
 * @param {object} props
 * @param {object[]} props.workgroups `{ id, name, approved }` each.
 */
export const WorkgroupsList = ({ workgroups }) => (
  <VStack align="stretch" spacing={2}>
    <Heading size="sm">Workgroups ({workgroups.length})</Heading>
    {workgroups.length === 0 ? (
      <Text fontSize="sm" color="gray.600">
        This institution has no workgroups yet.
      </Text>
    ) : (
      <UnorderedList spacing={1} aria-label="Workgroups">
        {workgroups.map((workgroup) => (
          <ListItem key={workgroup.id} fontSize="sm">
            <HStack>
              <Text>{workgroup.name}</Text>
              {/* NULL means an older workgroup; false means awaiting approval */}
              {workgroup.approved === false && (
                <Badge label="Awaiting approval" colorScheme="orange" />
              )}
            </HStack>
          </ListItem>
        ))}
      </UnorderedList>
    )}
  </VStack>
);
