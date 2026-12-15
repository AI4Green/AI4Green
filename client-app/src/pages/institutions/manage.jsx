import {
  FormControl,
  FormLabel,
  HStack,
  Input,
  Text,
  VStack,
} from "@chakra-ui/react";
import { useAllInstitutions } from "api";
import { ActionButton } from "components/core/action-button";
import { Badge } from "components/core/Badge";
import { Breadcrumbs } from "components/core/breadcrumbs";
import {
  DataTable,
  DataTableColumnHeader,
  DataTableGlobalFilter,
} from "components/core/data-table";
import { Modal } from "components/core/modal";
import { ConfirmRemoval } from "components/institutions/members";
import { useInstitutionAction } from "components/institutions/use-institution-action";
import { INSTITUTION_STATUS, SITE_ROLES } from "constants";
import { useBackendApi, useUser } from "contexts";
import { DefaultContentLayout } from "layouts/default";
import { NotFound } from "pages/error";
import { useMemo, useState } from "react";
import {
  FaArchive,
  FaCheck,
  FaPen,
  FaTimes,
  FaTrash,
  FaUserShield,
} from "react-icons/fa";
import { useNavigate } from "react-router-dom";

// short labels: the status column is narrow
const STATUS_BADGES = {
  [INSTITUTION_STATUS.Pending]: { label: "Pending", color: "orange" },
  [INSTITUTION_STATUS.Active]: { label: "Active", color: "green" },
  [INSTITUTION_STATUS.Archived]: { label: "Archived", color: "gray" },
};

/**
 * Asks for one line of text, e.g. a new name or an email address.
 *
 * @param {object} props
 * @param {object|null} props.prompt `{ title, label, initialValue, caption,
 *   onSubmit(value) }`, or null when closed.
 * @param {Function} props.onClose Called to close it.
 * @param {boolean} props.isLoading Whether the action is running.
 */
const TextPrompt = ({ prompt, onClose, isLoading }) => {
  const [value, setValue] = useState("");
  const [shownFor, setShownFor] = useState(null);
  // start from the prompt's value each time a new prompt opens
  if (prompt !== shownFor) {
    setShownFor(prompt);
    setValue(prompt?.initialValue ?? "");
  }
  return (
    <Modal
      title={prompt?.title}
      body={
        <FormControl isRequired>
          <FormLabel htmlFor="institution-prompt">{prompt?.label}</FormLabel>
          <Input
            id="institution-prompt"
            value={value}
            onChange={(e) => setValue(e.target.value)}
          />
        </FormControl>
      }
      isOpen={!!prompt}
      onClose={onClose}
      onAction={() => value.trim() && prompt?.onSubmit(value.trim())}
      actionBtnCaption={prompt?.caption}
      actionBtnColorScheme="blue"
      isLoading={isLoading}
    />
  );
};

/** What a Site Admin can do to one institution. */
const InstitutionActions = ({ institution, onPrompt, onConfirm }) => {
  const { institutions } = useBackendApi();
  const { run } = useInstitutionAction(institution.id);
  const isPending = institution.status === INSTITUTION_STATUS.Pending;
  const isActive = institution.status === INSTITUTION_STATUS.Active;
  const name = institution.name;

  const actions = {
    approve: {
      isEligible: () => isPending,
      icon: <FaCheck />,
      label: "Approve",
      onClick: () =>
        run(
          () => institutions.approve(institution.id),
          `${name} has been approved.`,
        ),
    },
    deny: {
      isEligible: () => isPending,
      icon: <FaTimes />,
      label: "Deny",
      onClick: () =>
        onConfirm({
          title: "Deny institution request",
          description:
            "Deny this request? The institution is deleted and its requester told.",
          value: name,
          caption: "Deny",
          onConfirm: () =>
            run(
              () => institutions.deny(institution.id),
              `The request for ${name} has been denied.`,
            ),
        }),
    },
    rename: {
      isEligible: () => !isPending,
      icon: <FaPen />,
      label: "Rename",
      onClick: () =>
        onPrompt({
          title: "Rename institution",
          label: "New name",
          initialValue: name,
          caption: "Rename",
          onSubmit: (newName) =>
            run(
              () => institutions.update(institution.id, { name: newName }),
              `${name} is now ${newName}.`,
              { refreshProfile: true },
            ),
        }),
    },
    assignAdmin: {
      isEligible: () => isActive && !institution.isDefault,
      icon: <FaUserShield />,
      label: "Assign an Admin",
      onClick: () =>
        onPrompt({
          title: `Assign an Admin of ${name}`,
          label: "The new Admin's email address",
          initialValue: "",
          caption: "Assign",
          onSubmit: (email) =>
            run(
              () => institutions.assignAdmin(institution.id, email),
              `${email} is now an Admin of ${name}.`,
            ),
        }),
    },
    archive: {
      isEligible: () => isActive && !institution.isDefault,
      icon: <FaArchive />,
      label: "Archive",
      onClick: () =>
        onConfirm({
          title: "Archive institution",
          description:
            "Archive this institution? It becomes read-only for everyone but Site Admins.",
          value: name,
          caption: "Archive",
          onConfirm: () =>
            run(
              () => institutions.archive(institution.id),
              `${name} has been archived.`,
            ),
        }),
    },
    delete: {
      isEligible: () => !isPending && !institution.isDefault,
      icon: <FaTrash />,
      label: "Delete",
      onClick: () =>
        onConfirm({
          title: "Delete institution",
          description:
            "Delete this institution? Only one with no workgroups, templates or other members can be deleted; archive it otherwise.",
          value: name,
          caption: "Delete",
          onConfirm: () =>
            run(
              () => institutions.remove(institution.id),
              `${name} has been deleted.`,
            ),
        }),
    },
  };

  return (
    // keep clicks and keys on the menu from opening the row
    <HStack onClick={(e) => e.stopPropagation()}>
      <ActionButton actions={actions} size="xs" />
    </HStack>
  );
};

const people = (list) =>
  list.map((person) => (
    <Text key={person.email} fontSize="sm">
      {person.fullName}
      <Text as="span" color="gray.600" fontSize="xs">
        {" "}
        {person.email}
      </Text>
    </Text>
  ));

const columns = ({ onPrompt, onConfirm }) => [
  {
    accessorKey: "name",
    header: ({ column }) => (
      <DataTableColumnHeader column={column} title="Institution" />
    ),
    cell: ({ row }) => (
      <HStack>
        <Text fontWeight="medium">{row.original.name}</Text>
        {row.original.isDefault && <Badge label="Default" colorScheme="gray" />}
      </HStack>
    ),
  },
  {
    accessorKey: "status",
    header: ({ column }) => (
      <DataTableColumnHeader column={column} title="Status" />
    ),
    cell: ({ row }) => {
      const badge = STATUS_BADGES[row.original.status];
      return <Badge label={badge.label} colorScheme={badge.color} />;
    },
    meta: { width: 1 },
  },
  {
    accessorKey: "memberCount",
    header: ({ column }) => (
      <DataTableColumnHeader column={column} title="Members" />
    ),
    meta: { width: 1 },
  },
  {
    accessorKey: "workgroupCount",
    header: ({ column }) => (
      <DataTableColumnHeader column={column} title="Workgroups" />
    ),
    meta: { width: 1 },
  },
  {
    id: "people",
    header: "Admins",
    cell: ({ row }) => {
      const institution = row.original;
      if (institution.isDefault) {
        return (
          <Text fontSize="sm" color="gray.600">
            Site Admins
          </Text>
        );
      }
      if (institution.status === INSTITUTION_STATUS.Pending) {
        return (
          <VStack align="start" spacing={0}>
            <Text fontSize="xs" color="gray.600">
              Requested by
            </Text>
            {institution.requestedBy && people([institution.requestedBy])}
          </VStack>
        );
      }
      return institution.admins.length > 0 ? (
        <VStack align="start" spacing={0}>
          {people(institution.admins)}
        </VStack>
      ) : (
        <Badge label="No Admin" colorScheme="red" />
      );
    },
  },
  {
    id: "actions",
    header: "Actions",
    cell: ({ row }) => (
      <InstitutionActions
        institution={row.original}
        onPrompt={onPrompt}
        onConfirm={onConfirm}
      />
    ),
    meta: { width: 1 },
  },
];

/**
 * Site Admins manage every institution: approve or deny requests, rename,
 * archive or delete, and assign Admins. Pending requests are listed first.
 */
export const ManageInstitutions = () => {
  const { user, isLoading } = useUser();
  if (isLoading) return null;
  if (user?.siteRole !== SITE_ROLES.SiteAdmin) return <NotFound />;
  return <ManageInstitutionsPage />;
};

const ORDER = {
  [INSTITUTION_STATUS.Pending]: 0,
  [INSTITUTION_STATUS.Active]: 1,
  [INSTITUTION_STATUS.Archived]: 2,
};

const ManageInstitutionsPage = () => {
  const { data: institutions } = useAllInstitutions();
  const navigate = useNavigate();
  const [searchValue, setSearchValue] = useState("");
  const [prompt, setPrompt] = useState(null);
  const [confirm, setConfirm] = useState(null);
  const [isBusy, setIsBusy] = useState(false);

  const busy = (action) => async (value) => {
    setIsBusy(true);
    const result = await action(value);
    setIsBusy(false);
    return result;
  };

  const onPrompt = (next) =>
    setPrompt({
      ...next,
      onSubmit: busy(async (value) => {
        if (await next.onSubmit(value)) setPrompt(null);
      }),
    });
  const onConfirm = (next) =>
    setConfirm({
      ...next,
      onConfirm: busy(async () => {
        await next.onConfirm();
        setConfirm(null);
      }),
    });

  const tableData = useMemo(
    () =>
      [...institutions]
        .sort(
          (a, b) =>
            ORDER[a.status] - ORDER[b.status] || a.name.localeCompare(b.name),
        )
        .map((institution) => ({
          ...institution,
          targetPath: `../${institution.id}`,
        })),
    [institutions],
  );
  const pending = institutions.filter(
    (institution) => institution.status === INSTITUTION_STATUS.Pending,
  ).length;

  return (
    <DefaultContentLayout>
      <Breadcrumbs
        items={[
          { label: "Home", href: "/" },
          { label: "Institutions", href: "/institutions" },
          { label: "Manage institutions" },
        ]}
      />
      <HStack>
        <Text fontSize="lg" fontWeight="semibold">
          Manage institutions
        </Text>
        {pending > 0 && (
          <Badge label={`${pending} awaiting approval`} colorScheme="orange" />
        )}
      </HStack>
      <DataTable
        data={tableData}
        columns={columns({ onPrompt, onConfirm })}
        globalFilter={searchValue}
        onRowClick={(row) => navigate(row.targetPath)}
      >
        <HStack flex={1} justifyContent="flex-start">
          <DataTableGlobalFilter
            searchValue={searchValue}
            setSearchValue={setSearchValue}
            placeholder="Search institutions"
          />
        </HStack>
      </DataTable>
      <TextPrompt
        prompt={prompt}
        onClose={() => setPrompt(null)}
        isLoading={isBusy}
      />
      <ConfirmRemoval
        target={confirm}
        onClose={() => setConfirm(null)}
        isLoading={isBusy}
      />
    </DefaultContentLayout>
  );
};
