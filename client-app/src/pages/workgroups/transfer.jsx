import {
  Alert,
  AlertIcon,
  Box,
  Button,
  Divider,
  FormControl,
  FormHelperText,
  FormLabel,
  Heading,
  HStack,
  ListItem,
  Select,
  Text,
  UnorderedList,
  VStack,
} from "@chakra-ui/react";
import { useInstitutionsList, useWorkgroupTransfers } from "api";
import { Breadcrumbs } from "components/core/breadcrumbs";
import {
  TransferActions,
  TransferApprovals,
  TransferStatusBadge,
} from "components/institutions/transfers";
import { useInstitutionAction } from "components/institutions/use-institution-action";
import { INSTITUTION_STATUS, TRANSFER_STATUS } from "constants";
import { useBackendApi } from "contexts";
import { DefaultContentLayout } from "layouts/default";
import { useState } from "react";
import { useParams } from "react-router-dom";

/**
 * Chooses an institution to move the workgroup to, and starts the transfer.
 *
 * @param {object} props
 * @param {object} props.workgroup The workgroup, with its `institution`.
 */
const StartTransfer = ({ workgroup }) => {
  const { institutions } = useBackendApi();
  const { data: allInstitutions } = useInstitutionsList();
  const { run, isBusy } = useInstitutionAction();
  const [targetId, setTargetId] = useState("");
  const targets = allInstitutions.filter(
    (institution) =>
      institution.status === INSTITUTION_STATUS.Active &&
      institution.id !== workgroup.institution.id,
  );

  return (
    <VStack align="stretch" spacing={3}>
      <Heading size="sm">Move to another institution</Heading>
      <Text fontSize="sm">
        Moving a workgroup needs the approval of one of its Principal
        Investigators, an Admin of {workgroup.institution.name} and an Admin of
        the institution it moves to. Your approval is given when you start the
        transfer. When everyone has approved:
      </Text>
      <UnorderedList fontSize="sm" spacing={1} pl={4}>
        <ListItem>
          its workbooks, reactions and inventory move with it;
        </ListItem>
        <ListItem>
          its members who don&apos;t belong to the new institution become
          Members of it;
        </ListItem>
        <ListItem>
          pending data export and reaction approval requests are cancelled, and
          the people who made them are told;
        </ListItem>
        <ListItem>COSHH forms keep the templates they were made from.</ListItem>
      </UnorderedList>
      <FormControl maxW="md">
        <FormLabel fontSize="sm">Institution</FormLabel>
        <Select
          size="sm"
          placeholder="Choose an institution"
          value={targetId}
          onChange={(event) => setTargetId(event.target.value)}
        >
          {targets.map((institution) => (
            <option key={institution.id} value={institution.id}>
              {institution.name}
            </option>
          ))}
        </Select>
        <FormHelperText>
          Only Active institutions are listed. If yours isn&apos;t here, request
          it on the Institutions page first.
        </FormHelperText>
      </FormControl>
      <Box>
        <Button
          size="sm"
          colorScheme="green"
          isDisabled={!targetId}
          isLoading={isBusy}
          onClick={async () => {
            const transfer = await run(
              () => institutions.startTransfer(workgroup.id, Number(targetId)),
              `Transfer of ${workgroup.name} started.`,
              { refreshProfile: true },
            );
            if (transfer) setTargetId("");
          }}
        >
          Start transfer
        </Button>
      </Box>
    </VStack>
  );
};

/**
 * One transfer: where it goes, who has approved it, and the user's actions.
 *
 * @param {object} props
 * @param {object} props.transfer The transfer.
 */
const TransferSummary = ({ transfer }) => (
  <VStack
    align="stretch"
    spacing={2}
    borderWidth={1}
    borderRadius={4}
    p={3}
    aria-label={`Transfer to ${transfer.to.name}`}
  >
    <HStack justify="space-between" wrap="wrap">
      <HStack>
        <Text fontWeight="medium" fontSize="sm">
          {transfer.from.name} → {transfer.to.name}
        </Text>
        <TransferStatusBadge status={transfer.status} />
      </HStack>
      <TransferActions transfer={transfer} />
    </HStack>
    <Text fontSize="xs" color="gray.600">
      Requested by {transfer.requestedBy ?? "a deleted user"} on{" "}
      {new Date(transfer.createdAt).toLocaleDateString()}
      {transfer.decidedAt &&
        transfer.status === TRANSFER_STATUS.Denied &&
        ` · denied by ${transfer.decidedBy ?? "a deleted user"} on ${new Date(transfer.decidedAt).toLocaleDateString()}`}
      {transfer.decidedAt &&
        transfer.status === TRANSFER_STATUS.Completed &&
        ` · completed on ${new Date(transfer.decidedAt).toLocaleDateString()}`}
    </Text>
    {transfer.status === TRANSFER_STATUS.Pending && (
      <TransferApprovals transfer={transfer} />
    )}
  </VStack>
);

/**
 * A workgroup's transfers between institutions: start one, follow and decide
 * the pending one, and see past ones. For its PIs, its institution's Admins
 * and the parties to its transfers.
 */
export const WorkgroupTransferPage = () => {
  const { workgroupId } = useParams();
  const { data } = useWorkgroupTransfers(workgroupId);
  const { workgroup, transfers, canStart } = data;
  const pending = transfers.find((t) => t.status === TRANSFER_STATUS.Pending);
  const past = transfers.filter((t) => t.status !== TRANSFER_STATUS.Pending);

  return (
    <DefaultContentLayout>
      <Breadcrumbs
        items={[
          { label: "Home", href: "/" },
          { label: "Institutions", href: "/institutions" },
          {
            label: workgroup.institution.name,
            href: `/institutions/${workgroup.institution.id}`,
          },
          { label: `Move ${workgroup.name}` },
        ]}
      />
      <VStack align="start" spacing={1}>
        <Heading size="md">Move {workgroup.name}</Heading>
        <Text fontSize="sm" color="gray.600">
          Belongs to {workgroup.institution.name}
        </Text>
      </VStack>

      {pending ? (
        <VStack align="stretch" spacing={2}>
          <Heading size="sm">Waiting for approval</Heading>
          <TransferSummary transfer={pending} />
        </VStack>
      ) : workgroup.approved === false ? (
        <Alert status="info">
          <AlertIcon />
          This workgroup is awaiting approval. It can be moved once it has been
          approved.
        </Alert>
      ) : (
        canStart && <StartTransfer workgroup={workgroup} />
      )}

      {past.length > 0 && (
        <>
          <Divider />
          <VStack align="stretch" spacing={2}>
            <Heading size="sm">Earlier transfers</Heading>
            {past.map((transfer) => (
              <TransferSummary key={transfer.id} transfer={transfer} />
            ))}
          </VStack>
        </>
      )}
    </DefaultContentLayout>
  );
};
