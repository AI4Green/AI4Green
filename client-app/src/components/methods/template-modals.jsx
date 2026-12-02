import { HStack, Spinner, Stack, Text } from "@chakra-ui/react";
import { TextAreaField, TextField } from "components/inventory/form-fields";
import {
  ErrorMessage,
  INV,
  InvButton,
  InvModal,
  Muted,
  underline,
} from "components/inventory/ui";
import { describeWorkupError } from "components/workups/errors";
import { Form, Formik } from "formik";
import { useId, useState } from "react";
import * as Yup from "yup";

import { ROLE_LABELS } from "./method-options";

/*
 * Method templates. These follow the workup template modals
 * (components/workups/template-modals.jsx), but a method template keeps more:
 * the setup, the conditions and the order of addition by role and position, so
 * the text and the list of what each template holds are different.
 */

const saveTemplateSchema = Yup.object({
  name: Yup.string()
    .trim()
    .required("Give the template a name.")
    .max(200, "Use 200 characters or fewer."),
  description: Yup.string().max(2000, "Use 2000 characters or fewer."),
});

/**
 * "Reactant 1, then Solvent 1 + Reagent 1, then Reactant 2": the order of
 * addition a template holds, by role and position in the reaction table.
 * @param {object[]} additions The template's addition patterns.
 * @returns {string}
 */
const describeOrder = (additions) =>
  additions
    .map((addition, index) => {
      const names = (addition.components ?? [])
        .map(
          (component) =>
            `${ROLE_LABELS[component.role] ?? component.role} ${
              component.index === null ? "?" : component.index + 1
            }`,
        )
        .join(" + ");
      if (index === 0) return names;
      return addition.withPrevious ? `with ${names}` : `then ${names}`;
    })
    .join(", ");

/**
 * Asks for a name and description, then saves the reaction's method as a
 * workbook template.
 * @param {{ isOpen: boolean, onClose: () => void, onSave: (values: object) => Promise<void> }} props
 */
export const SaveTemplateModal = ({ isOpen, onClose, onSave }) => {
  const formId = `save-method-template-${useId()}`;
  const [error, setError] = useState(null);
  const [isSaving, setIsSaving] = useState(false);

  const handleClose = () => {
    setError(null);
    onClose();
  };

  const handleSubmit = async (values) => {
    setError(null);
    setIsSaving(true);
    try {
      await onSave({
        name: values.name.trim(),
        description: values.description.trim(),
      });
      handleClose();
    } catch (e) {
      console.error(e);
      setError(await describeWorkupError(e));
    } finally {
      setIsSaving(false);
    }
  };

  return (
    <InvModal
      isOpen={isOpen}
      onClose={handleClose}
      title="Save method as template"
      actionLabel="Save template"
      formId={formId}
      isLoading={isSaving}
    >
      {error && <ErrorMessage>{error}</ErrorMessage>}
      <Formik
        initialValues={{ name: "", description: "" }}
        validationSchema={saveTemplateSchema}
        onSubmit={handleSubmit}
      >
        <Stack as={Form} id={formId} noValidate spacing="16px">
          <Text m={0} color={INV.muted}>
            Saves the setup, conditions and order of addition so anyone in this
            workbook can reuse them. Components are saved by their place in the
            reaction table (e.g. the first reagent), not by name.
          </Text>
          <TextField
            name="name"
            label="Template name"
            maxLength={200}
            isRequired
            autoFocus
          />
          <TextAreaField
            name="description"
            label="Description"
            rows={3}
            maxLength={2000}
          />
        </Stack>
      </Formik>
    </InvModal>
  );
};

/** One template in the list, with what it holds and its buttons. */
const TemplateRow = ({ template, canUse, onUse, onDelete }) => {
  const [busy, setBusy] = useState(null);

  const run = async (action, name) => {
    setBusy(name);
    try {
      await action(template);
    } finally {
      setBusy(null);
    }
  };

  const order = describeOrder(template.additions ?? []);

  return (
    <Stack
      as="li"
      listStyleType="none"
      border="1px solid"
      borderColor={INV.line}
      borderRadius="12px"
      p="12px"
      spacing="8px"
      aria-label={template.name}
    >
      <HStack align="start" spacing="8px">
        <Stack spacing="2px" flex="1">
          <Text m={0} fontWeight={600}>
            {template.name}
          </Text>
          {template.description && (
            <Text m={0} color={INV.muted}>
              {template.description}
            </Text>
          )}
          {template.creator && <Muted>Saved by {template.creator}</Muted>}
        </Stack>
        {canUse && (
          <InvButton
            primary
            onClick={() => run(onUse, "use")}
            isLoading={busy === "use"}
            isDisabled={busy !== null}
          >
            Use
          </InvButton>
        )}
        {template.canDelete && (
          <InvButton
            color={INV.danger}
            borderColor={INV.danger}
            _hover={{ bg: INV.dangerSoft, ...underline }}
            onClick={() => run(onDelete, "delete")}
            isLoading={busy === "delete"}
            isDisabled={busy !== null}
          >
            Delete
          </InvButton>
        )}
      </HStack>
      {order && <Muted>Order of addition: {order}</Muted>}
    </Stack>
  );
};

/**
 * Lists the workbook's method templates. "Use" replaces the reaction's method
 * with the template's; a template's creator can also delete it.
 * @param {{
 *   isOpen: boolean,
 *   onClose: () => void,
 *   templates: object[] | undefined,
 *   isLoading: boolean,
 *   loadError: boolean,
 *   canUse: boolean,
 *   onUse: (template: object) => Promise<void>,
 *   onDelete: (template: object) => Promise<void>,
 * }} props
 */
export const TemplatesModal = ({
  isOpen,
  onClose,
  templates,
  isLoading,
  loadError,
  canUse,
  onUse,
  onDelete,
}) => {
  const [error, setError] = useState(null);

  const handleClose = () => {
    setError(null);
    onClose();
  };

  const wrap = (action) => async (template) => {
    setError(null);
    try {
      await action(template);
    } catch (e) {
      console.error(e);
      setError(await describeWorkupError(e));
    }
  };

  const handleUse = wrap(async (template) => {
    await onUse(template);
    handleClose();
  });

  let body;
  if (loadError) {
    body = (
      <ErrorMessage mb={0}>
        Couldn't load the templates. Try refreshing the page.
      </ErrorMessage>
    );
  } else if (isLoading) {
    body = <Spinner color={INV.accent} aria-label="Loading templates" />;
  } else if (!templates?.length) {
    body = (
      <Text m={0} color={INV.muted}>
        No method templates in this workbook yet. Fill in a method, then use
        "Save as template".
      </Text>
    );
  } else {
    body = (
      <Stack as="ul" spacing="12px" m={0} p={0}>
        {templates.map((template) => (
          <TemplateRow
            key={template.id}
            template={template}
            canUse={canUse}
            onUse={handleUse}
            onDelete={wrap(onDelete)}
          />
        ))}
      </Stack>
    );
  }

  return (
    <InvModal
      isOpen={isOpen}
      onClose={handleClose}
      title="Method templates"
      size="lg"
    >
      <Stack spacing="12px">
        {canUse && templates?.length > 0 && (
          <Text m={0} color={INV.muted}>
            Using a template replaces this reaction's setup, conditions and
            order of addition.
          </Text>
        )}
        {error && <ErrorMessage mb={0}>{error}</ErrorMessage>}
        {body}
      </Stack>
    </InvModal>
  );
};
