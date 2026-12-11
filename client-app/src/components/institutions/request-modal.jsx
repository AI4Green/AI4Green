import { Text, VStack } from "@chakra-ui/react";
import { FormikInput, TextAreaField } from "components/core/forms";
import { Modal } from "components/core/modal";
import { useBackendApi } from "contexts";
import { Form, Formik } from "formik";
import { useRef } from "react";
import { object, string } from "yup";
import { useInstitutionAction } from "./use-institution-action";

const validationSchema = object().shape({
  name: string()
    .trim()
    .min(3, "Institution names must be at least 3 characters long")
    .max(200, "Institution names can be at most 200 characters long")
    .required("Institution name required"),
  description: string().max(2000, "At most 2000 characters"),
  contactEmail: string().email("Enter a valid email address"),
});

/**
 * Requests a new institution. It stays Pending until a Site Admin approves it,
 * and the requester then becomes its Admin.
 *
 * @param {object} props
 * @param {boolean} props.isOpen Whether the modal is shown.
 * @param {Function} props.onClose Called to close it.
 * @param {Function} [props.onRequested] Called with the new institution.
 */
export const RequestInstitutionModal = ({ isOpen, onClose, onRequested }) => {
  const { institutions } = useBackendApi();
  const { run, isBusy } = useInstitutionAction();
  const formRef = useRef();

  const handleSubmit = async (values) => {
    const institution = await run(
      () =>
        institutions.request({
          name: values.name.trim(),
          description: values.description,
          contactEmail: values.contactEmail,
        }),
      "Institution requested. A Site Admin will review it.",
    );
    if (institution) {
      formRef.current?.resetForm();
      onClose();
      onRequested?.(institution);
    }
  };

  const body = (
    <Formik
      innerRef={formRef}
      initialValues={{ name: "", description: "", contactEmail: "" }}
      validationSchema={validationSchema}
      onSubmit={handleSubmit}
    >
      <Form noValidate>
        <VStack align="stretch" spacing={4}>
          <Text fontSize="sm" color="gray.600">
            A Site Admin reviews each request. Once it is approved you become
            the institution&apos;s Admin, and colleagues can ask to join it.
          </Text>
          <FormikInput name="name" label="Institution name" isRequired />
          <TextAreaField name="description" title="Description" />
          <FormikInput name="contactEmail" label="Contact email" type="email" />
        </VStack>
      </Form>
    </Formik>
  );

  return (
    <Modal
      title="Request an institution"
      body={body}
      isOpen={isOpen}
      onClose={() => {
        formRef.current?.resetForm();
        onClose();
      }}
      onAction={() => formRef.current?.handleSubmit()}
      actionBtnCaption="Request"
      isLoading={isBusy}
    />
  );
};
