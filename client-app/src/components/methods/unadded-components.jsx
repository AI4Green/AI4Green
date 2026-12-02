import {
  HStack,
  Menu,
  MenuButton,
  MenuItem,
  MenuList,
  Text,
  Wrap,
  WrapItem,
} from "@chakra-ui/react";
import { INV, InvButton, Muted, underline } from "components/inventory/ui";
import { FaChevronDown, FaPlus } from "react-icons/fa";

import {
  ROLE_LABELS,
  componentId,
  componentLabel,
  componentRef,
} from "./method-options";

/**
 * Adds reaction table components to the order of addition. Components not
 * added yet are shown as buttons, so the order can be built by clicking them in
 * turn; the menu can add any component again (e.g. a second portion).
 * @param {{
 *   tableComponents: object[],
 *   additions: object[],
 *   onAdd: (components: { role: string, key: string }[]) => Promise<void>,
 *   isAdding: boolean,
 * }} props
 */
export const UnaddedComponents = ({
  tableComponents,
  additions,
  onAdd,
  isAdding,
}) => {
  const added = new Set(
    additions.flatMap((addition) => addition.components.map(componentId)),
  );
  const unadded = tableComponents.filter((c) => !added.has(componentId(c)));

  if (tableComponents.length === 0) {
    return (
      <Muted fontSize="13px">
        Add reactants, reagents and solvents to the reaction table to build the
        order of addition.
      </Muted>
    );
  }

  return (
    <HStack spacing="12px" align="start" flexWrap="wrap">
      {unadded.length > 0 ? (
        <Wrap spacing="6px" align="center" flex="1">
          <WrapItem>
            <Text as="span" m={0} fontSize="13px" color={INV.muted}>
              Not added yet:
            </Text>
          </WrapItem>
          {unadded.map((component) => (
            <WrapItem key={componentId(component)}>
              <InvButton
                leftIcon={<FaPlus />}
                minH="32px"
                h="32px"
                fontSize="13px"
                isDisabled={isAdding}
                onClick={() => onAdd([componentRef(component)])}
                title={`Add ${component.name} (${ROLE_LABELS[component.role]})`}
              >
                {componentLabel(component, component.defaultForm)}
              </InvButton>
            </WrapItem>
          ))}
        </Wrap>
      ) : (
        <Text as="span" m={0} fontSize="13px" color={INV.muted} flex="1">
          Everything in the reaction table has been added.
        </Text>
      )}
      <Menu isLazy>
        <MenuButton
          as={InvButton}
          minH="32px"
          h="32px"
          fontSize="13px"
          rightIcon={<FaChevronDown />}
          isLoading={isAdding}
        >
          Add again
        </MenuButton>
        <MenuList
          zIndex="dropdown"
          borderRadius="12px"
          borderColor={INV.line}
          fontSize="14px"
        >
          {tableComponents.map((component) => (
            <MenuItem
              key={componentId(component)}
              _hover={{ bg: INV.accentSoft, ...underline }}
              _focus={{ bg: INV.accentSoft, ...underline }}
              onClick={() => onAdd([componentRef(component)])}
            >
              {ROLE_LABELS[component.role]}:{" "}
              {componentLabel(component, component.defaultForm)}
            </MenuItem>
          ))}
        </MenuList>
      </Menu>
    </HStack>
  );
};
