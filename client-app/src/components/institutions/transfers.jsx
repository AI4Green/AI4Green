import {
  Button,
  Heading,
  HStack,
  Link,
  List,
  ListIcon,
  ListItem,
  Table,
  TableContainer,
  Tbody,
  Td,
  Text,
  Th,
  Thead,
  Tr,
  VStack,
} from "@chakra-ui/react";
import { useInstitutionTransfers } from "api";
import { Badge } from "components/core/Badge";
import { TRANSFER_STATUS } from "constants";
import { useBackendApi } from "contexts";
import { FaCheckCircle, FaRegClock } from "react-icons/fa";
import { Link as RouterLink } from "react-router-dom";
import { useInstitutionAction } from "./use-institution-action";

const STATUS_BADGES = {
  [TRANSFER_STATUS.Pending]: { label: "Waiting for approval", color: "orange" },
  [TRANSFER_STATUS.Completed]: { label: "Completed", color: "green" },
  [TRANSFER_STATUS.Denied]: { label: "Denied", color: "red" },
};

const formatDate = (value) => new Date(value).toLocaleDateString();

/** A badge for a transfer's status. */
export const TransferStatusBadge = ({ status }) => {
  const badge = STATUS_BADGES[status];
  return badge ? <Badge label={badge.label} colorScheme={badge.color} /> : null;
};

/**
 * Who has approved a transfer: one line for each of the PI and the two
 * institutions' Admins.
 *
 * @param {object} props
 * @param {object} props.transfer The transfer.
 */
export const TransferApprovals = ({ transfer }) => {
  const institutionFor = { source: transfer.from, target: transfer.to };
  return (
    <List spacing={1} aria-label="Approvals">
      {transfer.approvals.map((approval) => {
        const institution = institutionFor[approval.party];
        const label = institution
          ? `Admin of ${institution.name}${institution.isDefault ? " (a Site Admin)" : ""}`
          : approval.label;
        return (
          <ListItem key={approval.party} fontSize="sm">
            <ListIcon
              as={approval.approvedAt ? FaCheckCircle : FaRegClock}
              color={approval.approvedAt ? "green.500" : "gray.400"}
            />
            {label}:{" "}
            {approval.approvedAt
              ? `approved${approval.approvedBy ? ` by ${approval.approvedBy}` : ""} on ${formatDate(approval.approvedAt)}`
              : "waiting"}
          </ListItem>
        );
      })}
    </List>
  );
};

/**
 * Approve and Deny buttons for a transfer, shown when the user may use them.
 *
 * @param {object} props
 * @param {object} props.transfer The transfer.
 * @param {string} [props.size] The buttons' size.
 */
export const TransferActions = ({ transfer, size = "sm" }) => {
  const { institutions } = useBackendApi();
  const { run, isBusy } = useInstitutionAction();
  const name = transfer.workgroup.name;
  return (
    <HStack>
      {transfer.canApprove && (
        <Button
          size={size}
          colorScheme="green"
          isDisabled={isBusy}
          aria-label={`Approve moving ${name}`}
          onClick={() =>
            run(
              () => institutions.approveTransfer(transfer.id),
              `You have approved moving ${name}.`,
              { refreshProfile: true },
            )
          }
        >
          Approve
        </Button>
      )}
      {transfer.canDeny && (
        <Button
          size={size}
          colorScheme="red"
          variant="outline"
          isDisabled={isBusy}
          aria-label={`Deny moving ${name}`}
          onClick={() =>
            run(
              () => institutions.denyTransfer(transfer.id),
              `Moving ${name} has been denied.`,
            )
          }
        >
          Deny
        </Button>
      )}
    </HStack>
  );
};

/**
 * The transfers waiting to move workgroups into or out of an institution, for
 * its Admins (Site Admins for the Default Institution).
 *
 * @param {object} props
 * @param {object} props.institution The institution.
 */
export const InstitutionTransfers = ({ institution }) => {
  const { data: transfers } = useInstitutionTransfers(institution.id, true);
  return (
    <VStack align="stretch" spacing={2}>
      <Heading size="sm">Workgroup transfers ({transfers.length})</Heading>
      {transfers.length === 0 ? (
        <Text fontSize="sm" color="gray.600">
          No workgroups are waiting to move into or out of this institution.
        </Text>
      ) : (
        <TableContainer borderRadius={4} borderWidth={1}>
          <Table size="sm" aria-label="Workgroup transfers">
            <Thead bgColor="gray.50">
              <Tr>
                <Th textTransform="none">Workgroup</Th>
                <Th textTransform="none">From</Th>
                <Th textTransform="none">To</Th>
                <Th textTransform="none">Approvals</Th>
                <Th />
              </Tr>
            </Thead>
            <Tbody>
              {transfers.map((transfer) => (
                <Tr key={transfer.id}>
                  <Td>
                    <Link
                      as={RouterLink}
                      to={`/workgroups/${transfer.workgroup.id}/transfer`}
                      color="blue.600"
                    >
                      {transfer.workgroup.name}
                    </Link>
                    <Text fontSize="xs" color="gray.600">
                      Requested by {transfer.requestedBy ?? "a deleted user"} on{" "}
                      {formatDate(transfer.createdAt)}
                    </Text>
                  </Td>
                  <Td>{transfer.from.name}</Td>
                  <Td>{transfer.to.name}</Td>
                  <Td whiteSpace="normal" minW="220px">
                    <TransferApprovals transfer={transfer} />
                  </Td>
                  <Td textAlign="right">
                    <TransferActions transfer={transfer} size="xs" />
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
