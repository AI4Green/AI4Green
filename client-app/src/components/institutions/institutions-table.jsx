import { Button, HStack, Text } from "@chakra-ui/react";
import { useInstitutionsList } from "api";
import { Badge } from "components/core/Badge";
import {
  DataTable,
  DataTableColumnHeader,
  DataTableGlobalFilter,
} from "components/core/data-table";
import { INSTITUTION_STATUS, MEMBERSHIP_STATUS } from "constants";
import { useBackendApi } from "contexts";
import { NewButton } from "layouts/default";
import { useMemo, useState } from "react";
import { useNavigate } from "react-router-dom";
import { RequestInstitutionModal } from "./request-modal";
import { useInstitutionAction } from "./use-institution-action";

/**
 * The user's standing in an institution, and the action they can take.
 * Requests that haven't been approved yet show as Pending; otherwise anyone who
 * isn't a member can ask to join (except the Default Institution, which
 * everyone already belongs to).
 */
const MembershipCell = ({ institution }) => {
  const { institutions } = useBackendApi();
  const { run, isBusy } = useInstitutionAction(institution.id);
  const membership = institution.myMembership;

  if (institution.status === INSTITUTION_STATUS.Pending) {
    return <Badge label="Awaiting approval" colorScheme="orange" />;
  }
  if (membership?.status === MEMBERSHIP_STATUS.Pending) {
    return <Badge label="Request sent" colorScheme="orange" />;
  }
  if (membership) {
    return <Badge label={membership.role} colorScheme="green" />;
  }
  return (
    <Button
      size="xs"
      colorScheme="green"
      variant="outline"
      isLoading={isBusy}
      aria-label={`Request to join ${institution.name}`}
      // the row opens the institution on Enter; keep the button's keys here
      onKeyDown={(e) => e.stopPropagation()}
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
};

const columns = [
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
    accessorKey: "description",
    header: ({ column }) => (
      <DataTableColumnHeader column={column} title="Description" />
    ),
    meta: { width: "sm" },
  },
  {
    accessorKey: "memberCount",
    header: ({ column }) => (
      <DataTableColumnHeader column={column} title="Members" />
    ),
    meta: { width: 1 },
  },
  {
    id: "membership",
    header: "You",
    cell: ({ row }) => <MembershipCell institution={row.original} />,
    meta: { width: 1 },
  },
];

/**
 * Searchable list of Active institutions (and the user's own Pending requests),
 * from which they can ask to join one or request a new one.
 */
export const InstitutionsTable = () => {
  const { data: institutions } = useInstitutionsList();
  const navigate = useNavigate();
  const [searchValue, setSearchValue] = useState("");
  const [isRequestOpen, setIsRequestOpen] = useState(false);

  const tableData = useMemo(
    () =>
      institutions.map((institution) => ({
        ...institution,
        description: institution.description || "",
        targetPath: `${institution.id}`,
      })),
    [institutions],
  );

  return (
    <DataTable
      data={tableData}
      columns={columns}
      globalFilter={searchValue}
      onRowClick={(row) => navigate(row.targetPath)}
    >
      <HStack flex={1} justifyContent="flex-start">
        <DataTableGlobalFilter
          searchValue={searchValue}
          setSearchValue={setSearchValue}
          placeholder="Search institutions"
        />
        <NewButton
          label="Request an institution"
          onClick={() => setIsRequestOpen(true)}
        />
        <RequestInstitutionModal
          isOpen={isRequestOpen}
          onClose={() => setIsRequestOpen(false)}
        />
      </HStack>
    </DataTable>
  );
};
