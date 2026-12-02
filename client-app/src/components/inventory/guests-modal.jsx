import {
  Box,
  Flex,
  Spinner,
  Table,
  Tbody,
  Text,
  Thead,
  Tr,
  VisuallyHidden,
} from "@chakra-ui/react";
import { useInventoryGuests } from "api";
import { useBackendApi } from "contexts";
import { Form, Formik } from "formik";
import { object, string } from "yup";
import { TextField } from "./form-fields.jsx";
import {
  EmptyState,
  ErrorMessage,
  INV,
  InvButton,
  InvModal,
  InvTd,
  InvTh,
  LinkButton,
  Muted,
  tableProps,
} from "./ui.jsx";
import { useInventoryAction } from "./use-inventory-action.js";
import { formatDate } from "./utils.jsx";

const FORM_ID = "inv-guest-form";

/**
 * Builds the validation schema. The server checks the workgroup exists; this
 * catches the owner itself and workgroups that are already guests.
 * @param {string} workgroupName The owner workgroup.
 * @param {object[]} guests The current guests.
 */
const buildSchema = (workgroupName, guests) => {
  const taken = guests.map((guest) => guest.name.trim().toLowerCase());
  return object({
    workgroup: string()
      .trim()
      .required("Enter the name of a workgroup")
      .max(200, "Workgroup names are shorter than this")
      .test(
        "not-self",
        "A workgroup can't share its inventory with itself",
        (value) =>
          (value ?? "").trim().toLowerCase() !== workgroupName.toLowerCase(),
      )
      .test(
        "not-already-shared",
        "The inventory is already shared with this workgroup",
        (value) => !taken.includes((value ?? "").trim().toLowerCase()),
      ),
  });
};

/**
 * Lists the workgroups an inventory is shared with, and shares it with more.
 * Guests' principal investigators and senior researchers can use the stock;
 * only the owner's can manage the inventory or its guests.
 * @param {object} props
 * @param {string} props.workgroupName The workgroup that owns the inventory.
 * @param {() => void} props.onClose Closes the modal.
 */
export function GuestsModal({ workgroupName, onClose }) {
  const { inventory } = useBackendApi();
  const {
    data: guests,
    error: loadError,
    mutate,
  } = useInventoryGuests(workgroupName);
  const { run, isLoading, error } = useInventoryAction(workgroupName);

  const handleAdd = async (values, { resetForm }) => {
    const name = values.workgroup.trim();
    const ok = await run(async () => {
      await inventory.addGuest(workgroupName, name);
      await mutate();
    }, `Shared with ${name}`);
    if (ok) resetForm();
  };

  const handleRemove = (guest) =>
    run(async () => {
      await inventory.removeGuest(workgroupName, guest.id);
      await mutate();
    }, `Stopped sharing with ${guest.name}`);

  return (
    <InvModal isOpen onClose={onClose} title="Share inventory" size="lg">
      {error && <ErrorMessage>{error}</ErrorMessage>}
      <Text mb="16px">
        Guest workgroups see this inventory alongside their own. Their principal
        investigators and senior researchers can add, adjust, move and dispose
        of stock. Only this workgroup can manage locations, imports, exports and
        guests.
      </Text>

      {guests && (
        <Formik
          initialValues={{ workgroup: "" }}
          validationSchema={buildSchema(workgroupName, guests)}
          onSubmit={handleAdd}
        >
          <Flex
            as={Form}
            id={FORM_ID}
            noValidate
            gap="12px"
            align="flex-start"
            wrap="wrap"
            mb="20px"
          >
            <Box flex="1" minW="200px">
              <TextField
                name="workgroup"
                label="Workgroup name"
                placeholder="e.g. Smith Lab"
                isRequired
                autoFocus
              />
            </Box>
            <InvButton
              primary
              type="submit"
              form={FORM_ID}
              isLoading={isLoading}
              mt="26px"
            >
              Share
            </InvButton>
          </Flex>
        </Formik>
      )}

      {loadError && (
        <ErrorMessage>
          The guest workgroups couldn&apos;t be loaded. Close this and try
          again.
        </ErrorMessage>
      )}
      {!guests && !loadError && (
        <Flex align="center" gap="8px">
          <Spinner size="sm" color={INV.accent} />
          <Text>Loading…</Text>
        </Flex>
      )}
      {guests?.length === 0 && (
        <EmptyState>
          This inventory isn&apos;t shared with anyone yet.
        </EmptyState>
      )}
      {guests?.length > 0 && (
        <Table {...tableProps}>
          <Thead>
            <Tr>
              <InvTh>Workgroup</InvTh>
              <InvTh>Added</InvTh>
              <InvTh>
                <VisuallyHidden>Actions</VisuallyHidden>
              </InvTh>
            </Tr>
          </Thead>
          <Tbody>
            {guests.map((guest) => (
              <Tr key={guest.id}>
                <InvTd>
                  <Text as="b">{guest.name}</Text>
                  <Muted>{guest.institution}</Muted>
                </InvTd>
                <InvTd>
                  {/* addedAt is a timestamp; formatDate takes the date part */}
                  {formatDate(guest.addedAt?.slice(0, 10))}
                  {guest.addedBy && <Muted>by {guest.addedBy}</Muted>}
                </InvTd>
                <InvTd textAlign="right">
                  <LinkButton
                    aria-label={`Stop sharing with ${guest.name}`}
                    onClick={() => handleRemove(guest)}
                    isDisabled={isLoading}
                  >
                    Remove
                  </LinkButton>
                </InvTd>
              </Tr>
            ))}
          </Tbody>
        </Table>
      )}
    </InvModal>
  );
}
