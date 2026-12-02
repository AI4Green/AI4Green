import {
  Checkbox,
  FormControl,
  FormLabel,
  HStack,
  Input,
  InputGroup,
  InputRightAddon,
  Menu,
  MenuButton,
  MenuItemOption,
  MenuList,
  MenuOptionGroup,
  Select,
  Tag,
  TagCloseButton,
  TagLabel,
  Wrap,
  WrapItem,
} from "@chakra-ui/react";
import { INV, InvButton, underline } from "components/inventory/ui";
import { useId, useState } from "react";
import { FaChevronDown } from "react-icons/fa";

import { optionLabel } from "./method-options";

/*
 * Inputs for the method's setup, conditions and additions. Values are kept as
 * the user typed them; the backend cleans and validates them on save, and its
 * message is shown if a value is refused.
 */

const labelProps = { fontSize: "13px", fontWeight: 500, mb: "4px" };
const inputProps = {
  size: "sm",
  borderRadius: "8px",
  borderColor: INV.lineStrong,
  focusBorderColor: INV.accent,
  bg: "white",
};

/**
 * A labelled dropdown of method options.
 * @param {{
 *   label: string,
 *   choices: { value: string, label: string }[] | undefined,
 *   value: string | null,
 *   onChange: (value: string | null) => void,
 *   isDisabled: boolean,
 *   width?: string,
 * }} props
 */
export const OptionSelect = ({
  label,
  choices,
  value,
  onChange,
  isDisabled,
  width = "190px",
}) => {
  const id = `method-select-${useId()}`;
  return (
    <FormControl width={width}>
      <FormLabel htmlFor={id} {...labelProps}>
        {label}
      </FormLabel>
      <Select
        id={id}
        placeholder="Not set"
        value={value ?? ""}
        onChange={(e) => onChange(e.target.value || null)}
        isDisabled={isDisabled}
        {...inputProps}
      >
        {(choices ?? []).map((choice) => (
          <option key={choice.value} value={choice.value}>
            {choice.label}
          </option>
        ))}
      </Select>
    </FormControl>
  );
};

/**
 * A labelled number input with its unit.
 * @param {{
 *   label: string,
 *   unit: string,
 *   value: number | string | null,
 *   onChange: (value: string) => void,
 *   isDisabled: boolean,
 *   width?: string,
 *   min?: number,
 * }} props
 */
export const NumberField = ({
  label,
  unit,
  value,
  onChange,
  isDisabled,
  width = "150px",
  min,
}) => {
  const id = `method-number-${useId()}`;
  return (
    <FormControl width={width}>
      <FormLabel htmlFor={id} {...labelProps}>
        {label}
      </FormLabel>
      <InputGroup size="sm">
        <Input
          id={id}
          type="number"
          inputMode="decimal"
          step="any"
          min={min}
          value={value ?? ""}
          onChange={(e) => onChange(e.target.value)}
          isDisabled={isDisabled}
          {...inputProps}
        />
        <InputRightAddon borderRadius="0 8px 8px 0">{unit}</InputRightAddon>
      </InputGroup>
    </FormControl>
  );
};

// the units a duration can be typed in, as minutes per unit
const DURATION_UNITS = { min: 1, h: 60 };

/**
 * The unit a saved duration reads best in: hours for whole hours, else minutes.
 * @param {number | null} minutes The saved duration.
 * @returns {"min" | "h"}
 */
const bestUnit = (minutes) =>
  minutes && minutes >= 60 && minutes % 60 === 0 ? "h" : "min";

/**
 * A labelled duration, typed in minutes or hours and saved in minutes (the
 * unit the API stores).
 * @param {{
 *   label: string,
 *   minutes: number | string | null,
 *   onChange: (minutes: number | null) => void,
 *   isDisabled: boolean,
 *   width?: string,
 * }} props
 */
export const DurationField = ({
  label,
  minutes,
  onChange,
  isDisabled,
  width = "170px",
}) => {
  const id = `method-duration-${useId()}`;
  const [unit, setUnit] = useState(() => bestUnit(Number(minutes)));
  const [text, setText] = useState(() =>
    minutes === null || minutes === undefined || minutes === ""
      ? ""
      : String(Number(minutes) / DURATION_UNITS[bestUnit(Number(minutes))]),
  );

  const report = (nextText, nextUnit) => {
    const number = Number(nextText);
    onChange(
      nextText === "" || Number.isNaN(number)
        ? null
        : number * DURATION_UNITS[nextUnit],
    );
  };

  return (
    <FormControl width={width}>
      <FormLabel htmlFor={id} {...labelProps}>
        {label}
      </FormLabel>
      <HStack spacing="4px">
        <Input
          id={id}
          type="number"
          inputMode="decimal"
          step="any"
          min={0}
          value={text}
          onChange={(e) => {
            setText(e.target.value);
            report(e.target.value, unit);
          }}
          isDisabled={isDisabled}
          {...inputProps}
        />
        <Select
          aria-label={`${label} unit`}
          width="72px"
          flexShrink={0}
          value={unit}
          onChange={(e) => {
            setUnit(e.target.value);
            report(text, e.target.value);
          }}
          isDisabled={isDisabled}
          {...inputProps}
        >
          <option value="min">min</option>
          <option value="h">h</option>
        </Select>
      </HStack>
    </FormControl>
  );
};

/**
 * A labelled checkbox.
 * @param {{ label: string, isChecked: boolean, onChange: (checked: boolean) => void, isDisabled: boolean }} props
 */
export const CheckField = ({ label, isChecked, onChange, isDisabled }) => (
  <Checkbox
    size="sm"
    colorScheme="green"
    isChecked={isChecked}
    onChange={(e) => onChange(e.target.checked)}
    isDisabled={isDisabled}
    alignSelf="end"
    pb="6px"
  >
    {label}
  </Checkbox>
);

/**
 * Several method options at once (vessel preparations, attachments): the
 * chosen ones as removable tags, and a menu to choose more.
 * @param {{
 *   label: string,
 *   options: object | undefined,
 *   group: string,
 *   values: string[],
 *   onChange: (values: string[]) => void,
 *   isDisabled: boolean,
 * }} props `options` is the whole `useMethodOptions` result and `group` the
 *   dropdown in it.
 */
export const MultiOptionField = ({
  label,
  options,
  group,
  values,
  onChange,
  isDisabled,
}) => {
  const labelId = `method-multi-${useId()}`;
  return (
    <FormControl as="fieldset" aria-labelledby={labelId}>
      <FormLabel as="legend" id={labelId} {...labelProps}>
        {label}
      </FormLabel>
      <Wrap spacing="6px" align="center">
        {values.map((value) => (
          <WrapItem key={value}>
            <Tag size="md" borderRadius="999px" bg={INV.accentSoft}>
              <TagLabel color={INV.accentHover}>
                {optionLabel(options, group, value)}
              </TagLabel>
              {!isDisabled && (
                <TagCloseButton
                  aria-label={`Remove ${optionLabel(options, group, value)}`}
                  onClick={() => onChange(values.filter((v) => v !== value))}
                />
              )}
            </Tag>
          </WrapItem>
        ))}
        {!isDisabled && (
          <WrapItem>
            <Menu closeOnSelect={false} isLazy>
              <MenuButton
                as={InvButton}
                size="sm"
                minH="32px"
                h="32px"
                rightIcon={<FaChevronDown />}
              >
                {values.length ? "Change" : "Choose"}
              </MenuButton>
              <MenuList
                maxH="50vh"
                overflowY="auto"
                zIndex="dropdown"
                borderRadius="12px"
                borderColor={INV.line}
                fontSize="14px"
              >
                <MenuOptionGroup
                  type="checkbox"
                  value={values}
                  onChange={(next) =>
                    // keep the order the options are listed in
                    onChange(
                      (options?.[group] ?? [])
                        .map((option) => option.value)
                        .filter((value) => next.includes(value)),
                    )
                  }
                >
                  {(options?.[group] ?? []).map((option) => (
                    <MenuItemOption
                      key={option.value}
                      value={option.value}
                      _hover={{ bg: INV.accentSoft, ...underline }}
                      _focus={{ bg: INV.accentSoft, ...underline }}
                    >
                      {option.label}
                    </MenuItemOption>
                  ))}
                </MenuOptionGroup>
              </MenuList>
            </Menu>
          </WrapItem>
        )}
        {isDisabled && values.length === 0 && (
          <WrapItem fontSize="13px" color={INV.muted}>
            None
          </WrapItem>
        )}
      </Wrap>
    </FormControl>
  );
};
