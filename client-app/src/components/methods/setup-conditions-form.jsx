import {
  FormControl,
  FormLabel,
  HStack,
  Heading,
  Stack,
  Textarea,
  Wrap,
  WrapItem,
} from "@chakra-ui/react";
import { INV } from "components/inventory/ui";
import { useBackendApi } from "contexts";
import { useCallback, useId, useMemo, useState } from "react";

import {
  CheckField,
  DurationField,
  MultiOptionField,
  NumberField,
  OptionSelect,
} from "./method-fields";
import { blankToNull } from "./method-options";
import { SaveStatus } from "./save-status";
import { useAutosave } from "./use-autosave";

/** Turns empty inputs into nulls before saving. */
const cleanValues = (values) =>
  Object.fromEntries(
    Object.entries(values).map(([key, value]) => [key, blankToNull(value)]),
  );

/** A small heading for a group of fields. */
const GroupHeading = ({ children }) => (
  <Heading as="h4" m={0} fontSize="14px" fontWeight={600} color={INV.ink}>
    {children}
  </Heading>
);

/**
 * The reaction's setup (ORD ReactionSetup: vessel, material, volume,
 * preparations, attachments, environment) and conditions (ORD
 * ReactionConditions: temperature, pressure and atmosphere, stirring, reflux,
 * time). Saved automatically shortly after the user stops typing.
 * @param {{
 *   method: { setup: object, conditions: object },
 *   options: object,
 *   canEdit: boolean,
 *   reactionNames: { workgroup: string, workbook: string, reaction: string },
 *   onSaved: (response: object) => void,
 * }} props `onSaved` gets the whole method response after each save.
 */
export const SetupConditionsForm = ({
  method,
  options,
  canEdit,
  reactionNames,
  onSaved,
}) => {
  const { methods: api } = useBackendApi();
  const detailsId = `method-details-${useId()}`;
  const [setup, setSetup] = useState(method.setup);
  const [conditions, setConditions] = useState(method.conditions);
  const values = useMemo(() => ({ setup, conditions }), [setup, conditions]);

  const save = useCallback(
    async (current) => {
      const response = await api.updateSetup(reactionNames, {
        setup: cleanValues(current.setup),
        conditions: cleanValues(current.conditions),
      });
      onSaved(response);
    },
    [api, reactionNames, onSaved],
  );
  const { status, error, markDirty } = useAutosave(values, save, canEdit);

  const setSetupValue = (key) => (value) => {
    markDirty();
    setSetup((current) => ({ ...current, [key]: value }));
  };
  const setConditionValue = (key) => (value) => {
    markDirty();
    setConditions((current) => ({ ...current, [key]: value }));
  };

  const isDisabled = !canEdit;
  const showPressure =
    conditions.pressureControl === "PRESSURIZED" ||
    conditions.pressureBar !== null;

  return (
    <Stack spacing="16px">
      <HStack justify="space-between">
        <GroupHeading>Setup</GroupHeading>
        <SaveStatus status={status} error={error} />
      </HStack>
      <Wrap spacing="12px">
        <WrapItem>
          <OptionSelect
            label="Vessel"
            choices={options.vesselType}
            value={setup.vesselType}
            onChange={setSetupValue("vesselType")}
            isDisabled={isDisabled}
          />
        </WrapItem>
        <WrapItem>
          <OptionSelect
            label="Material"
            choices={options.vesselMaterial}
            value={setup.vesselMaterial}
            onChange={setSetupValue("vesselMaterial")}
            isDisabled={isDisabled}
            width="150px"
          />
        </WrapItem>
        <WrapItem>
          <NumberField
            label="Volume"
            unit="mL"
            min={0}
            value={setup.vesselVolumeMl}
            onChange={setSetupValue("vesselVolumeMl")}
            isDisabled={isDisabled}
          />
        </WrapItem>
        <WrapItem>
          <OptionSelect
            label="Environment"
            choices={options.environment}
            value={setup.environment}
            onChange={setSetupValue("environment")}
            isDisabled={isDisabled}
            width="160px"
          />
        </WrapItem>
      </Wrap>
      <Wrap spacing="24px">
        <WrapItem>
          <MultiOptionField
            label="Vessel preparation"
            options={options}
            group="vesselPreparation"
            values={setup.vesselPreparations ?? []}
            onChange={setSetupValue("vesselPreparations")}
            isDisabled={isDisabled}
          />
        </WrapItem>
        <WrapItem>
          <MultiOptionField
            label="Attachments"
            options={options}
            group="vesselAttachment"
            values={setup.vesselAttachments ?? []}
            onChange={setSetupValue("vesselAttachments")}
            isDisabled={isDisabled}
          />
        </WrapItem>
      </Wrap>

      <GroupHeading>Conditions</GroupHeading>
      <Wrap spacing="12px">
        <WrapItem>
          <OptionSelect
            label="Heating or cooling"
            choices={options.temperatureControl}
            value={conditions.temperatureControl}
            onChange={setConditionValue("temperatureControl")}
            isDisabled={isDisabled}
          />
        </WrapItem>
        <WrapItem>
          <NumberField
            label="Temperature"
            unit="°C"
            value={conditions.temperatureC}
            onChange={setConditionValue("temperatureC")}
            isDisabled={isDisabled}
            width="130px"
          />
        </WrapItem>
        <WrapItem>
          <CheckField
            label="Reflux"
            isChecked={Boolean(conditions.reflux)}
            onChange={setConditionValue("reflux")}
            isDisabled={isDisabled}
          />
        </WrapItem>
        <WrapItem>
          <DurationField
            label="Reaction time"
            minutes={conditions.reactionTimeMin}
            onChange={setConditionValue("reactionTimeMin")}
            isDisabled={isDisabled}
          />
        </WrapItem>
      </Wrap>
      <Wrap spacing="12px">
        <WrapItem>
          <OptionSelect
            label="Atmosphere"
            choices={options.atmosphere}
            value={conditions.atmosphere}
            onChange={setConditionValue("atmosphere")}
            isDisabled={isDisabled}
            width="170px"
          />
        </WrapItem>
        <WrapItem>
          <OptionSelect
            label="Pressure control"
            choices={options.pressureControl}
            value={conditions.pressureControl}
            onChange={setConditionValue("pressureControl")}
            isDisabled={isDisabled}
          />
        </WrapItem>
        {showPressure && (
          <WrapItem>
            <NumberField
              label="Pressure"
              unit="bar"
              min={0}
              value={conditions.pressureBar}
              onChange={setConditionValue("pressureBar")}
              isDisabled={isDisabled}
              width="130px"
            />
          </WrapItem>
        )}
      </Wrap>
      <Wrap spacing="12px">
        <WrapItem>
          <OptionSelect
            label="Stirring"
            choices={options.stirringMethod}
            value={conditions.stirringMethod}
            onChange={setConditionValue("stirringMethod")}
            isDisabled={isDisabled}
            width="170px"
          />
        </WrapItem>
        <WrapItem>
          <NumberField
            label="Stirring speed"
            unit="rpm"
            min={0}
            value={conditions.stirringRpm}
            onChange={setConditionValue("stirringRpm")}
            isDisabled={isDisabled}
          />
        </WrapItem>
        <WrapItem>
          <OptionSelect
            label="Or stirring rate"
            choices={options.stirringRate}
            value={conditions.stirringRate}
            onChange={setConditionValue("stirringRate")}
            isDisabled={isDisabled}
            width="140px"
          />
        </WrapItem>
      </Wrap>
      <FormControl>
        <FormLabel
          htmlFor={detailsId}
          fontSize="13px"
          fontWeight={500}
          mb="4px"
        >
          Other details
        </FormLabel>
        <Textarea
          id={detailsId}
          size="sm"
          rows={2}
          maxLength={5000}
          borderRadius="8px"
          borderColor={INV.lineStrong}
          focusBorderColor={INV.accent}
          bg="white"
          placeholder="e.g. monitored by TLC; protected from light"
          value={conditions.details ?? ""}
          onChange={(e) => setConditionValue("details")(e.target.value)}
          isDisabled={isDisabled}
        />
      </FormControl>
    </Stack>
  );
};
