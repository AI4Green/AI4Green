import {
  Box,
  FormControl,
  FormLabel,
  HStack,
  Input,
  Menu,
  MenuButton,
  MenuItem,
  MenuList,
  Popover,
  PopoverArrow,
  PopoverBody,
  PopoverContent,
  PopoverFooter,
  PopoverTrigger,
  Select,
  Spacer,
  Stack,
  Text,
  Wrap,
  WrapItem,
  useDisclosure,
} from "@chakra-ui/react";
import {
  Badge,
  focusRing,
  INV,
  InvButton,
  underline,
} from "components/inventory/ui";
import { StepIconButton } from "components/workups/step-icon-button";
import { useBackendApi } from "contexts";
import { useCallback, useId, useMemo, useState } from "react";
import {
  FaArrowDown,
  FaArrowUp,
  FaLevelUpAlt,
  FaPlus,
  FaTimes,
  FaTrash,
} from "react-icons/fa";

import {
  CheckField,
  DurationField,
  NumberField,
  OptionSelect,
} from "./method-fields";
import {
  blankToNull,
  componentId,
  componentLabel,
  componentRef,
} from "./method-options";
import { SaveStatus } from "./save-status";
import { useAutosave } from "./use-autosave";

// the addition values the row edits, keyed as the API sends them
const EDITABLE_KEYS = [
  "withPrevious",
  "form",
  "speed",
  "device",
  "durationMin",
  "temperatureC",
  "holdTimeMin",
  "concentrationM",
  "solutionSolventKey",
  "solutionSolventName",
  "notes",
];
// the solution solvent dropdown's entry for a solvent not in the reaction table
const OTHER_SOLVENT = "__other__";

/** The values the row edits, from a saved addition. */
const editableValues = (addition) =>
  Object.fromEntries(EDITABLE_KEYS.map((key) => [key, addition[key]]));

/** A delete button that asks for confirmation first. */
const DeleteAdditionButton = ({ label, onDelete }) => {
  const { isOpen, onOpen, onClose } = useDisclosure();
  const [isDeleting, setIsDeleting] = useState(false);

  const handleDelete = async () => {
    setIsDeleting(true);
    const deleted = await onDelete();
    setIsDeleting(false);
    if (deleted) onClose();
  };

  return (
    <Popover isOpen={isOpen} onOpen={onOpen} onClose={onClose} placement="left">
      <PopoverTrigger>
        <StepIconButton
          danger
          icon={<FaTrash />}
          aria-label={`Delete addition of ${label}`}
        />
      </PopoverTrigger>
      <PopoverContent
        width="auto"
        borderRadius="12px"
        borderColor={INV.line}
        color={INV.ink}
        _focusVisible={focusRing}
      >
        <PopoverArrow />
        <PopoverBody fontSize="14px">Remove this addition?</PopoverBody>
        <PopoverFooter
          display="flex"
          justifyContent="flex-end"
          gap="8px"
          borderColor={INV.line}
        >
          <InvButton onClick={onClose} isDisabled={isDeleting}>
            Cancel
          </InvButton>
          <InvButton danger onClick={handleDelete} isLoading={isDeleting}>
            Remove
          </InvButton>
        </PopoverFooter>
      </PopoverContent>
    </Popover>
  );
};

/**
 * The components of an addition, with their amounts from the reaction table.
 * Components can be added (pre-mixed before adding) or removed while there is
 * more than one.
 */
const AdditionComponents = ({
  addition,
  form,
  tableComponents,
  canEdit,
  onChangeComponents,
}) => {
  const components = addition.components;
  const inAddition = new Set(components.map(componentId));
  const addable = tableComponents.filter(
    (c) => !inAddition.has(componentId(c)),
  );

  return (
    <Wrap spacing="6px" align="center">
      {components.map((component) => (
        <WrapItem key={componentId(component)} alignItems="center" gap="4px">
          <Text as="span" m={0} fontWeight={600} fontSize="14px">
            {componentLabel(component, form)}
          </Text>
          {!component.inTable && (
            <Badge
              tone="low"
              title="Update the reaction table or remove it here"
            >
              Not in reaction table
            </Badge>
          )}
          {canEdit && components.length > 1 && (
            <StepIconButton
              icon={<FaTimes />}
              aria-label={`Remove ${component.name} from this addition`}
              onClick={() =>
                onChangeComponents(
                  components
                    .filter((c) => componentId(c) !== componentId(component))
                    .map(componentRef),
                )
              }
            />
          )}
        </WrapItem>
      ))}
      {canEdit && addable.length > 0 && (
        <WrapItem>
          <Menu isLazy>
            <MenuButton
              as={StepIconButton}
              icon={<FaPlus />}
              aria-label="Mix another component into this addition"
              title="Mix another component into this addition"
            />
            <MenuList
              zIndex="dropdown"
              borderRadius="12px"
              borderColor={INV.line}
              fontSize="14px"
            >
              {addable.map((component) => (
                <MenuItem
                  key={componentId(component)}
                  _hover={{ bg: INV.accentSoft, ...underline }}
                  _focus={{ bg: INV.accentSoft, ...underline }}
                  onClick={() =>
                    onChangeComponents([
                      ...components.map(componentRef),
                      componentRef(component),
                    ])
                  }
                >
                  {componentLabel(component, component.defaultForm)}
                </MenuItem>
              ))}
            </MenuList>
          </Menu>
        </WrapItem>
      )}
    </Wrap>
  );
};

/**
 * The solvent a solution is made up in: one of the reaction table's solvents,
 * or another typed by name.
 */
const SolutionSolventField = ({ values, solvents, onChange, isDisabled }) => {
  const id = `method-solvent-${useId()}`;
  const [isOther, setIsOther] = useState(
    !values.solutionSolventKey && Boolean(values.solutionSolventName),
  );
  const selected = isOther ? OTHER_SOLVENT : values.solutionSolventKey ?? "";

  const handleSelect = (value) => {
    if (value === OTHER_SOLVENT) {
      setIsOther(true);
      onChange({ solutionSolventKey: null });
      return;
    }
    setIsOther(false);
    onChange({ solutionSolventKey: value || null, solutionSolventName: null });
  };

  return (
    <HStack spacing="8px" align="end">
      <FormControl width="170px">
        <FormLabel htmlFor={id} fontSize="13px" fontWeight={500} mb="4px">
          In solvent
        </FormLabel>
        <Select
          id={id}
          size="sm"
          borderRadius="8px"
          borderColor={INV.lineStrong}
          focusBorderColor={INV.accent}
          bg="white"
          placeholder="Not set"
          value={selected}
          onChange={(e) => handleSelect(e.target.value)}
          isDisabled={isDisabled}
        >
          {solvents.map((solvent) => (
            <option key={solvent.key} value={solvent.key}>
              {solvent.name}
            </option>
          ))}
          <option value={OTHER_SOLVENT}>Other…</option>
        </Select>
      </FormControl>
      {isOther && (
        <Input
          aria-label="Solvent name"
          size="sm"
          width="150px"
          borderRadius="8px"
          borderColor={INV.lineStrong}
          focusBorderColor={INV.accent}
          bg="white"
          maxLength={200}
          placeholder="Solvent name"
          value={values.solutionSolventName ?? ""}
          onChange={(e) => onChange({ solutionSolventName: e.target.value })}
          isDisabled={isDisabled}
        />
      )}
    </HStack>
  );
};

/**
 * One addition in the order of addition (an ORD ReactionInput): what is added,
 * with its amounts from the reaction table, and how and when it's added.
 * Changes are saved automatically shortly after the user stops typing.
 * @param {{
 *   addition: object,
 *   position: number,
 *   isFirst: boolean,
 *   isLast: boolean,
 *   options: object,
 *   tableComponents: object[],
 *   canEdit: boolean,
 *   reactionNames: { workgroup: string, workbook: string, reaction: string },
 *   onMove: (direction: -1 | 1) => Promise<void>,
 *   onDelete: () => Promise<boolean>,
 *   onSaved: (response: object) => void,
 * }} props `tableComponents` are the reaction table's components; `onSaved`
 *   gets the whole method response after each save.
 */
export const AdditionRow = ({
  addition,
  position,
  isFirst,
  isLast,
  options,
  tableComponents,
  canEdit,
  reactionNames,
  onMove,
  onDelete,
  onSaved,
}) => {
  const { methods: api } = useBackendApi();
  const [values, setValues] = useState(() => editableValues(addition));
  const [componentError, setComponentError] = useState(null);

  const save = useCallback(
    async (current) => {
      const payload = Object.fromEntries(
        Object.entries(current).map(([key, value]) => [
          key,
          blankToNull(value),
        ]),
      );
      // the first addition can't be made with a previous one, e.g. after a move
      if (isFirst) payload.withPrevious = false;
      onSaved(await api.updateAddition(reactionNames, addition.id, payload));
    },
    [api, reactionNames, addition.id, isFirst, onSaved],
  );
  const { status, error, markDirty } = useAutosave(values, save, canEdit);

  const update = (changes) => {
    markDirty();
    setValues((current) => ({ ...current, ...changes }));
  };
  const setValue = (key) => (value) => update({ [key]: value });

  // changing the components saves straight away: it changes the amounts shown
  const handleChangeComponents = async (components) => {
    setComponentError(null);
    try {
      onSaved(
        await api.updateAddition(reactionNames, addition.id, { components }),
      );
    } catch (e) {
      console.error(e);
      setComponentError("Couldn't change the components. Please try again.");
    }
  };

  const solvents = useMemo(
    () => tableComponents.filter((c) => c.role === "SOLVENT"),
    [tableComponents],
  );
  const label = addition.components.map((c) => c.name).join(" and ");
  const isDisabled = !canEdit;
  const isSolution = values.form === "SOLUTION";
  const withPrevious = Boolean(values.withPrevious) && !isFirst;

  return (
    <Box
      as="li"
      listStyleType="none"
      aria-label={`Addition ${position}: ${label}`}
      bg="white"
      color={INV.ink}
      border="1px solid"
      borderColor={INV.line}
      borderLeftWidth="4px"
      borderLeftColor={withPrevious ? INV.lineStrong : INV.accent}
      borderRadius="12px"
      ml={withPrevious ? "24px" : 0}
      px="12px"
      py="8px"
    >
      <Stack spacing="8px">
        <HStack spacing="8px" align="start">
          {withPrevious ? (
            <Box
              pt="4px"
              color={INV.muted}
              title="Added at the same time as the one above"
            >
              <FaLevelUpAlt
                aria-hidden
                style={{ transform: "rotate(90deg)" }}
              />
            </Box>
          ) : (
            <Badge tone="muted">{position}</Badge>
          )}
          <Box flex="1" minW={0}>
            <AdditionComponents
              addition={addition}
              form={values.form}
              tableComponents={tableComponents}
              canEdit={canEdit}
              onChangeComponents={handleChangeComponents}
            />
          </Box>
          <Spacer />
          <SaveStatus
            status={componentError ? "error" : status}
            error={componentError ?? error}
          />
          {canEdit && (
            <HStack spacing="0" flexShrink={0}>
              <StepIconButton
                icon={<FaArrowUp />}
                aria-label="Move addition up"
                isDisabled={isFirst}
                onClick={() => onMove(-1)}
              />
              <StepIconButton
                icon={<FaArrowDown />}
                aria-label="Move addition down"
                isDisabled={isLast}
                onClick={() => onMove(1)}
              />
              <DeleteAdditionButton label={label} onDelete={onDelete} />
            </HStack>
          )}
        </HStack>

        <Wrap spacing="12px">
          <WrapItem>
            <OptionSelect
              label="Added as"
              choices={options.additionForm}
              value={values.form}
              onChange={setValue("form")}
              isDisabled={isDisabled}
              width="130px"
            />
          </WrapItem>
          {isSolution && (
            <>
              <WrapItem>
                <NumberField
                  label="Concentration"
                  unit="M"
                  min={0}
                  value={values.concentrationM}
                  onChange={setValue("concentrationM")}
                  isDisabled={isDisabled}
                  width="140px"
                />
              </WrapItem>
              <WrapItem>
                <SolutionSolventField
                  values={values}
                  solvents={solvents}
                  onChange={update}
                  isDisabled={isDisabled}
                />
              </WrapItem>
            </>
          )}
          <WrapItem>
            <OptionSelect
              label="Speed"
              choices={options.additionSpeed}
              value={values.speed}
              onChange={setValue("speed")}
              isDisabled={isDisabled}
              width="150px"
            />
          </WrapItem>
          <WrapItem>
            <OptionSelect
              label="Using"
              choices={options.additionDevice}
              value={values.device}
              onChange={setValue("device")}
              isDisabled={isDisabled}
              width="170px"
            />
          </WrapItem>
          <WrapItem>
            <DurationField
              label="Added over"
              minutes={values.durationMin}
              onChange={setValue("durationMin")}
              isDisabled={isDisabled}
            />
          </WrapItem>
          <WrapItem>
            <NumberField
              label="At"
              unit="°C"
              value={values.temperatureC}
              onChange={setValue("temperatureC")}
              isDisabled={isDisabled}
              width="110px"
            />
          </WrapItem>
          <WrapItem>
            <DurationField
              label="Then stirred for"
              minutes={values.holdTimeMin}
              onChange={setValue("holdTimeMin")}
              isDisabled={isDisabled}
            />
          </WrapItem>
          {!isFirst && (
            <WrapItem>
              <CheckField
                label="Same time as previous"
                isChecked={Boolean(values.withPrevious)}
                onChange={setValue("withPrevious")}
                isDisabled={isDisabled}
              />
            </WrapItem>
          )}
        </Wrap>

        <Input
          aria-label="Notes"
          size="sm"
          borderRadius="8px"
          borderColor={INV.lineStrong}
          focusBorderColor={INV.accent}
          bg="white"
          maxLength={5000}
          placeholder="Notes (optional)"
          value={values.notes ?? ""}
          onChange={(e) => setValue("notes")(e.target.value)}
          isDisabled={isDisabled}
        />
      </Stack>
    </Box>
  );
};
