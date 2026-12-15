import {
  Button,
  Heading,
  HStack,
  Select,
  Text,
  VStack,
} from "@chakra-ui/react";
import { useCoshhFormsFor } from "api";
import { INSTITUTION_PERMISSIONS, INSTITUTION_STATUS } from "constants";
import { useBackendApi } from "contexts";
import { useState } from "react";
import { useInstitutionAction } from "./use-institution-action";

const NONE = "";

/**
 * The COSHH template an institution's forms start from: preselected when its
 * members add a COSHH form to a reaction. Its H&S Admins and Admins choose a
 * stock template or one of its own.
 *
 * @param {object} props
 * @param {object} props.institution The institution.
 */
export const DefaultCoshhTemplate = ({ institution }) => {
  const current = institution.defaultCoshhTemplate;
  const canChoose =
    institution.status === INSTITUTION_STATUS.Active &&
    institution.permissions.includes(INSTITUTION_PERMISSIONS.ManageTemplates);

  return (
    <VStack align="stretch" spacing={2}>
      <Heading size="sm">Default COSHH template</Heading>
      {canChoose ? (
        <DefaultCoshhTemplateChooser institution={institution} />
      ) : (
        <Text fontSize="sm" color={current ? undefined : "gray.600"}>
          {current ? current.name : "None chosen."}
        </Text>
      )}
    </VStack>
  );
};

const DefaultCoshhTemplateChooser = ({ institution }) => {
  const { institutions } = useBackendApi();
  const { run, isBusy } = useInstitutionAction(institution.id);
  const { data: templates } = useCoshhFormsFor({
    institutionId: institution.id,
  });
  const saved = institution.defaultCoshhTemplate?.id;
  const [chosen, setChosen] = useState(saved ? String(saved) : NONE);

  return (
    <HStack align="start">
      <Select
        size="sm"
        maxW="md"
        value={chosen}
        aria-label="Default COSHH template"
        onChange={(e) => setChosen(e.target.value)}
      >
        <option value={NONE}>None</option>
        {templates.map((template) => (
          <option key={template.id} value={String(template.id)}>
            {template.isStock ? `${template.name} (stock)` : template.name}
          </option>
        ))}
      </Select>
      <Button
        size="sm"
        colorScheme="green"
        isLoading={isBusy}
        isDisabled={chosen === (saved ? String(saved) : NONE)}
        onClick={() =>
          run(
            () =>
              institutions.setDefaultCoshhTemplate(
                institution.id,
                chosen === NONE ? null : Number(chosen),
              ),
            "The default COSHH template has been saved.",
          )
        }
      >
        Save
      </Button>
    </HStack>
  );
};
