import {
  Button,
  Heading,
  HStack,
  ListItem,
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
import { useWorkgroupRequests } from "api";
import { Badge } from "components/core/Badge";
import { useBackendApi } from "contexts";
import { Link as RouterLink } from "react-router-dom";
import { useInstitutionAction } from "./use-institution-action";

/**
 * An institution's workgroups. Members who may request one get a link to the
 * (Jinja) request page with the institution chosen.
 *
 * @param {object} props
 * @param {object} props.institution The institution, with `workgroups`.
 * @param {boolean} props.canRequest Whether the user may request a workgroup.
 * @param {boolean} props.canTransfer Whether to link to each workgroup's
 *   transfer page (for the institution's Admins).
 */
export const WorkgroupsList = ({ institution, canRequest, canTransfer }) => {
  const { workgroups } = institution;
  return (
    <VStack align="stretch" spacing={2}>
      <HStack justify="space-between">
        <Heading size="sm">Workgroups ({workgroups.length})</Heading>
        {canRequest && (
          // a page outside the SPA, so a plain link rather than the router's
          <Button
            as="a"
            href={`/create_workgroup?institution=${encodeURIComponent(institution.id)}`}
            size="sm"
            colorScheme="green"
            variant="outline"
          >
            Request a workgroup
          </Button>
        )}
      </HStack>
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
                {canTransfer && workgroup.approved !== false && (
                  <Button
                    as={RouterLink}
                    to={`/workgroups/${workgroup.id}/transfer`}
                    size="xs"
                    variant="ghost"
                    colorScheme="blue"
                    aria-label={`Move ${workgroup.name}`}
                  >
                    Move
                  </Button>
                )}
              </HStack>
            </ListItem>
          ))}
        </UnorderedList>
      )}
    </VStack>
  );
};

/**
 * Requests for new workgroups in an institution, for its Admins (Site Admins
 * for the Default Institution) to approve or deny. Denying deletes the
 * workgroup.
 *
 * @param {object} props
 * @param {object} props.institution The institution.
 */
export const WorkgroupRequests = ({ institution }) => {
  const { institutions } = useBackendApi();
  const { data: requests } = useWorkgroupRequests(institution.id, true);
  const { run, isBusy } = useInstitutionAction(institution.id);

  return (
    <VStack align="stretch" spacing={2}>
      <Heading size="sm">Workgroup requests ({requests.length})</Heading>
      {requests.length === 0 ? (
        <Text fontSize="sm" color="gray.600">
          No workgroups are waiting for approval.
        </Text>
      ) : (
        <TableContainer borderRadius={4} borderWidth={1}>
          <Table size="sm" aria-label="Workgroup requests">
            <Thead bgColor="gray.50">
              <Tr>
                <Th textTransform="none">Workgroup</Th>
                <Th textTransform="none">Principal Investigator</Th>
                <Th textTransform="none">Reason</Th>
                <Th textTransform="none">Requested</Th>
                <Th />
              </Tr>
            </Thead>
            <Tbody>
              {requests.map((request) => (
                <Tr key={request.id}>
                  <Td>{request.name}</Td>
                  <Td>
                    {request.principalInvestigator}
                    <Text fontSize="xs" color="gray.600">
                      {request.email}
                    </Text>
                  </Td>
                  <Td whiteSpace="normal" minW="200px">
                    {request.info}
                  </Td>
                  <Td>{new Date(request.requestedAt).toLocaleDateString()}</Td>
                  <Td textAlign="right">
                    <HStack justify="flex-end">
                      <Button
                        size="xs"
                        colorScheme="green"
                        isDisabled={isBusy}
                        aria-label={`Approve workgroup ${request.name}`}
                        onClick={() =>
                          run(
                            () =>
                              institutions.approveWorkgroupRequest(
                                institution.id,
                                request.id,
                              ),
                            `${request.name} has been approved.`,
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
                        aria-label={`Deny workgroup ${request.name}`}
                        onClick={() =>
                          run(
                            () =>
                              institutions.denyWorkgroupRequest(
                                institution.id,
                                request.id,
                              ),
                            `${request.name} has been denied.`,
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
