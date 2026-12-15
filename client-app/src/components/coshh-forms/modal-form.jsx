import {
  Alert,
  AlertIcon,
  FormControl,
  FormHelperText,
  FormLabel,
  HStack,
  Icon,
  Select,
  Text,
  useToast,
  VStack,
} from "@chakra-ui/react";
import { errorMessage, useCoshhFormsList, useTemplateScopes } from "api";
import {
  FormikInput,
  MultiSelectField,
  TextAreaField,
} from "components/core/forms";
import { Modal, useModalState } from "components/core/modal";
import { GLOBAL_PARAMETERS } from "constants";
import { useBackendApi } from "contexts";
import { Field, Form, Formik } from "formik";
import { useEffect, useRef } from "react";
import { useTranslation } from "react-i18next";
import { FaLayerGroup } from "react-icons/fa";
import { useLocation, useNavigate, useSearchParams } from "react-router-dom";
import { object, string } from "yup";

export const CreateOrEditTemplateModal = () => {
  const [searchParams] = useSearchParams();
  const id = searchParams.get("id");
  const isEditAction = searchParams.get("action") === "edit";
  // "Import as new template" on a row opens this with that template as source
  const sourceParam = searchParams.get("source");

  const navigate = useNavigate();
  const location = useLocation();

  const { coshhForms: action } = useBackendApi();
  const { data: coshhForms, mutate } = useCoshhFormsList();
  const { data: scopes } = useTemplateScopes();

  const { t } = useTranslation();
  const toast = useToast();

  const formRef = useRef();

  const {
    isModalOpen,
    setIsModalOpen,
    isLoading,
    setIsLoading,
    feedback,
    setFeedback,
    handleReset,
  } = useModalState(location, navigate, formRef);

  const template = isEditAction
    ? coshhForms?.find((coshhForm) => coshhForm.id === Number(id))
    : null;

  useEffect(() => {
    setIsModalOpen(true);
  }, [id, isEditAction, setIsModalOpen]);

  const initialValues = () => {
    return template
      ? {
          name: template.name,
          description: template.description,
          templateType: "COSHH",
          source: [],
        }
      : {
          name: "",
          description: "",
          source: sourceParam ? [sourceParam] : [],
          templateType: "COSHH",
          scope: scopeValue(scopes[0]),
        };
  };

  const handleSubmit = async (values) => {
    try {
      setIsLoading(true);
      const model = {
        name: values.name,
        description: values.description,
        sourceId: values.source.length > 0 ? Number(values.source[0]) : null,
        templateType: values.templateType,
      };
      if (!template) {
        // the scope can't change once the template exists
        model.institutionId =
          values.scope === STOCK_SCOPE ? null : Number(values.scope);
      }
      const response = !template
        ? await action.create({ values: model })
        : await action.edit({ values: model, id: template.id });
      setIsLoading(false);

      if (response && (response.status === 204 || response.status === 200)) {
        toast({
          title: `Template ${!template ? "created" : "updated"}`,
          status: "success",
          duration: GLOBAL_PARAMETERS.ToastDuration,
          isClosable: true,
          position: "top",
        });
        handleReset();
        await mutate();
      }
    } catch (e) {
      setIsLoading(false);
      // the backend explains refusals, e.g. no permission in that scope
      setFeedback({
        status: "error",
        message: await errorMessage(
          e,
          e?.response?.status === 400
            ? t("feedback.error_400")
            : t("feedback.error"),
        ),
      });
    }
  };

  const modalBody = (
    <Formik
      enableReinitialize
      innerRef={formRef}
      initialValues={initialValues()}
      onSubmit={handleSubmit}
      validationSchema={validationSchema(coshhForms, template)}
    >
      <Form noValidate>
        <VStack align="stretch" spacing={4}>
          {feedback && (
            <Alert status={feedback.status}>
              <AlertIcon />
              {feedback.message}
            </Alert>
          )}
          <HStack spacing={5} align="start">
            <Icon
              as={FaLayerGroup}
              color={template ? "blue.500" : "green.500"}
              fontSize="5xl"
            />
            <VStack w="full" align="start">
              <FormikInput name="name" label="Template name" isRequired />
              <TextAreaField name="description" title="Template description" />
              {!template && (
                <>
                  <FormControl isRequired>
                    <FormLabel htmlFor="template-scope">Belongs to</FormLabel>
                    <Field as={Select} id="template-scope" name="scope">
                      {scopes.map((scope) => (
                        <option
                          key={scopeValue(scope)}
                          value={scopeValue(scope)}
                        >
                          {scope.name}
                        </option>
                      ))}
                    </Field>
                    <FormHelperText>
                      Stock templates can be used by every institution.
                    </FormHelperText>
                  </FormControl>
                  <Text fontSize="xs" color="gray.500" as="i">
                    Optionally import sections and fields from an existing
                    template, such as a stock template. Leave blank to create an
                    empty template.
                  </Text>
                  <MultiSelectField
                    name="source"
                    label="Import from"
                    options={coshhForms.map((source) => ({
                      label: source.isStock
                        ? `${source.name} (stock)`
                        : `${source.name} (${source.institutionName})`,
                      value: String(source.id),
                      description: source.description,
                    }))}
                  />
                </>
              )}
            </VStack>
          </HStack>
        </VStack>
      </Form>
    </Formik>
  );

  return (
    <Modal
      body={modalBody}
      title={`${!isEditAction ? "Create" : "Edit"} Template`}
      actionBtnCaption={!isEditAction ? "Create" : "Update"}
      onAction={() => formRef.current.handleSubmit()}
      actionBtnColorScheme={!isEditAction ? "green" : "blue"}
      isLoading={isLoading}
      isOpen={isModalOpen}
      onClose={handleReset}
    />
  );
};

// the scope selector's value for stock templates, which have no institution
const STOCK_SCOPE = "stock";

const scopeValue = (scope) =>
  scope?.institutionId == null ? STOCK_SCOPE : String(scope.institutionId);

// names must differ within a scope; a stock template and an institution's
// copy of it may share one
const validationSchema = (templates, current) =>
  object().shape({
    name: string()
      .required("Template name required")
      .test(
        "unique-in-scope",
        "A template with this name already exists here",
        function (name) {
          const scope = current
            ? scopeValue({ institutionId: current.institutionId })
            : this.parent.scope;
          return !templates.some(
            (x) =>
              (!current || x.id !== current.id) &&
              x.name === name &&
              scopeValue({ institutionId: x.institutionId }) === scope,
          );
        },
      ),
    description: string().required("Template description required"),
  });
