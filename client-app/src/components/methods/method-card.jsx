import {
  Box,
  HStack,
  Heading,
  Spinner,
  Stack,
  Text,
  useDisclosure,
} from "@chakra-ui/react";
import {
  useMethodOptions,
  useMethodProcedureText,
  useMethodTemplates,
  useReactionMethod,
} from "api";
import { ErrorMessage, INV, InvButton } from "components/inventory/ui";
import { ProcedurePreview } from "components/procedure-text/procedure-preview";
import { describeWorkupError } from "components/workups/errors";
import { useBackendApi } from "contexts";
import { useCallback, useEffect, useMemo, useState } from "react";
import { FaCopy, FaSave } from "react-icons/fa";

import { AdditionList } from "./addition-list";
import { SetupConditionsForm } from "./setup-conditions-form";
import { SaveTemplateModal, TemplatesModal } from "./template-modals";
import { UnaddedComponents } from "./unadded-components";

// how long a success message stays in the card
const NOTICE_DURATION_MS = 6000;
// sent by static/js/reaction_table/autosave.js when the reaction table is saved
const REACTION_TABLE_SAVED = "reaction-table-saved";

/** A heading for one part of the card. */
const SectionHeading = ({ children }) => (
  <Heading as="h4" m={0} fontSize="15px" fontWeight={600} color={INV.ink}>
    {children}
  </Heading>
);

/**
 * The method card on the reaction page: how the reaction is set up and run
 * (ORD ReactionSetup and ReactionConditions), the order and means of addition
 * of the reaction table's components (ORD ReactionInputs), and the method
 * written out as procedure text. Amounts always come from the reaction table.
 * @param {{ workgroup: string, workbook: string, reaction: string }} props
 */
export const MethodCard = ({ workgroup, workbook, reaction }) => {
  const reactionNames = useMemo(
    () => ({ workgroup, workbook, reaction }),
    [workgroup, workbook, reaction],
  );
  const workbookNames = useMemo(
    () => ({ workgroup, workbook }),
    [workgroup, workbook],
  );

  const { methods: api } = useBackendApi();
  const options = useMethodOptions();
  const method = useReactionMethod(reactionNames);
  const text = useMethodProcedureText(reactionNames);
  const templates = useMethodTemplates(workbookNames);
  const templatesModal = useDisclosure();
  const saveModal = useDisclosure();
  const [isAdding, setIsAdding] = useState(false);
  const [error, setError] = useState(null);
  // success messages show in the card rather than as Chakra toasts: the reaction
  // page has several React roots, and each one would draw every toast
  const [notice, setNotice] = useState(null);
  // remounts the setup form when the whole method is replaced (a template), so
  // it shows the new values rather than the ones it was holding
  const [formVersion, setFormVersion] = useState(0);

  const { mutate: mutateMethod } = method;
  const { mutate: mutateText } = text;

  useEffect(() => {
    if (!notice) return undefined;
    const timeout = setTimeout(() => setNotice(null), NOTICE_DURATION_MS);
    return () => clearTimeout(timeout);
  }, [notice]);

  // the amounts shown come from the reaction table, so reload when it's saved
  useEffect(() => {
    const reload = () => {
      mutateMethod();
      mutateText();
    };
    document.addEventListener(REACTION_TABLE_SAVED, reload);
    return () => document.removeEventListener(REACTION_TABLE_SAVED, reload);
  }, [mutateMethod, mutateText]);

  /** Puts a saved method into the cache and rewrites the procedure text. */
  const handleSaved = useCallback(
    (response) => {
      mutateMethod(response, { revalidate: false });
      mutateText();
    },
    [mutateMethod, mutateText],
  );

  if (method.error || options.error) {
    return (
      <ErrorMessage mb={0}>
        Couldn't load the reaction method. Try refreshing the page.
      </ErrorMessage>
    );
  }
  if (!method.data || !options.data) {
    return <Spinner size="sm" aria-label="Loading the reaction method" />;
  }

  const { canEdit, additions, components } = method.data;

  /** Runs a write, showing its error in the card if it fails. */
  const run = async (action) => {
    setError(null);
    try {
      await action();
      return true;
    } catch (e) {
      console.error(e);
      setError(await describeWorkupError(e));
      return false;
    }
  };

  const handleAdd = (componentRefs) =>
    run(async () => {
      setIsAdding(true);
      try {
        handleSaved(await api.addAddition(reactionNames, componentRefs));
      } finally {
        setIsAdding(false);
      }
    });

  const handleMove = (index, direction) =>
    run(async () => {
      const ids = additions.map((addition) => addition.id);
      const target = index + direction;
      [ids[index], ids[target]] = [ids[target], ids[index]];
      handleSaved(await api.reorderAdditions(reactionNames, ids));
    });

  const handleDelete = (addition) =>
    run(async () => {
      handleSaved(await api.deleteAddition(reactionNames, addition.id));
    });

  const handleUseTemplate = async (template) => {
    const { skipped, ...response } = await api.applyTemplate(
      reactionNames,
      template.id,
    );
    handleSaved(response);
    setFormVersion((version) => version + 1);
    setNotice(
      skipped.length
        ? `Used "${
            template.name
          }". The reaction table has nothing for: ${skipped.join(", ")}.`
        : `Used "${template.name}".`,
    );
  };

  const handleDeleteTemplate = async (template) => {
    await api.deleteTemplate(workbookNames, template.id);
    await templates.mutate();
  };

  const handleSaveTemplate = async (values) => {
    await api.saveAsTemplate(reactionNames, values);
    await templates.mutate();
    setNotice("Template saved");
  };

  return (
    <Stack spacing="16px" color={INV.ink}>
      <HStack spacing={2} flexWrap="wrap">
        <InvButton leftIcon={<FaCopy />} onClick={templatesModal.onOpen}>
          {canEdit ? "Start from template" : "Templates"}
        </InvButton>
        <InvButton leftIcon={<FaSave />} onClick={saveModal.onOpen}>
          Save as template
        </InvButton>
      </HStack>

      {notice && (
        <Text
          role="status"
          m={0}
          px="12px"
          py="10px"
          borderRadius="8px"
          bg={INV.accentSoft}
          color={INV.accentHover}
          fontSize="14px"
        >
          {notice}
        </Text>
      )}
      {error && <ErrorMessage mb={0}>{error}</ErrorMessage>}

      <Box
        bg="white"
        border="1px solid"
        borderColor={INV.line}
        borderRadius="12px"
        px="16px"
        py="12px"
      >
        <SetupConditionsForm
          key={formVersion}
          method={method.data.method}
          options={options.data}
          canEdit={canEdit}
          reactionNames={reactionNames}
          onSaved={handleSaved}
        />
      </Box>

      <Stack spacing="10px">
        <SectionHeading>Order of addition</SectionHeading>
        <AdditionList
          additions={additions}
          options={options.data}
          tableComponents={components}
          canEdit={canEdit}
          reactionNames={reactionNames}
          onMove={handleMove}
          onDelete={handleDelete}
          onSaved={handleSaved}
        />
        {canEdit && (
          <UnaddedComponents
            tableComponents={components}
            additions={additions}
            onAdd={handleAdd}
            isAdding={isAdding}
          />
        )}
      </Stack>

      <ProcedurePreview
        title="Procedure"
        swr={text}
        emptyMessage="Fill in the method to see it written out."
      />

      <TemplatesModal
        isOpen={templatesModal.isOpen}
        onClose={templatesModal.onClose}
        templates={templates.data}
        isLoading={!templates.data && !templates.error}
        loadError={Boolean(templates.error)}
        canUse={canEdit}
        onUse={handleUseTemplate}
        onDelete={handleDeleteTemplate}
      />
      <SaveTemplateModal
        isOpen={saveModal.isOpen}
        onClose={saveModal.onClose}
        onSave={handleSaveTemplate}
      />
    </Stack>
  );
};
