import { Box, Stack } from "@chakra-ui/react";
import { EmptyState, INV } from "components/inventory/ui";

import { AdditionRow } from "./addition-row";

/**
 * The order of addition: one row per addition, numbered, with simultaneous
 * additions ("same time as previous") indented under the one before.
 * @param {{
 *   additions: object[],
 *   options: object,
 *   tableComponents: object[],
 *   canEdit: boolean,
 *   reactionNames: { workgroup: string, workbook: string, reaction: string },
 *   onMove: (index: number, direction: -1 | 1) => Promise<void>,
 *   onDelete: (addition: object) => Promise<boolean>,
 *   onSaved: (response: object) => void,
 * }} props
 */
export const AdditionList = ({
  additions,
  options,
  tableComponents,
  canEdit,
  reactionNames,
  onMove,
  onDelete,
  onSaved,
}) => {
  if (additions.length === 0) {
    return (
      <Box
        border="1px dashed"
        borderColor={INV.lineStrong}
        borderRadius="12px"
        bg="white"
      >
        <EmptyState py="20px" fontSize="14px">
          {canEdit
            ? "Nothing added yet. Add the reaction table's components below, in the order they go in."
            : "No order of addition recorded."}
        </EmptyState>
      </Box>
    );
  }

  return (
    <Stack as="ol" spacing="8px" m={0} p={0}>
      {additions.map((addition, index) => (
        <AdditionRow
          key={addition.id}
          addition={addition}
          position={index + 1}
          isFirst={index === 0}
          isLast={index === additions.length - 1}
          options={options}
          tableComponents={tableComponents}
          canEdit={canEdit}
          reactionNames={reactionNames}
          onMove={(direction) => onMove(index, direction)}
          onDelete={() => onDelete(addition)}
          onSaved={onSaved}
        />
      ))}
    </Stack>
  );
};
