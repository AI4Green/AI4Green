import { Alert, AlertIcon, HStack, Text, Tooltip } from "@chakra-ui/react";
import { useCoshhForm } from "api/coshh-forms";
import { Badge } from "components/core/Badge";
import { Breadcrumbs } from "components/core/breadcrumbs";
import { Area } from "components/coshh-forms/canvas/area";
import { Section } from "components/coshh-forms/canvas/section";
import { TITLE_ICON_COMPONENTS } from "constants";
import { DefaultContentLayout } from "layouts/default";
import { useParams } from "react-router-dom";

export const CoshhFormCanvas = () => {
  const { coshhFormId } = useParams();
  const { data: coshhForm } = useCoshhForm(coshhFormId);
  const breadcrumbs = [
    {
      label: "Home",
      href: "/",
    },
    {
      label: "COSHH Form Management",
      href: "/coshh-form-management",
    },
    {
      label: coshhForm.name,
    },
  ];
  return (
    <DefaultContentLayout>
      <Breadcrumbs items={breadcrumbs} />
      <HStack spacing={4}>
        <Tooltip
          label={coshhForm.description}
          hasArrow
          placement="right"
          fontSize="xs"
        >
          <Text fontWeight="medium">{coshhForm.name}</Text>
        </Tooltip>
        <Badge
          label="COSHH Form"
          colorScheme="gray"
          leftIcon={TITLE_ICON_COMPONENTS.ProjectType}
          fontSize="xxs"
        />
        <Badge
          label={coshhForm.isStock ? "Stock" : coshhForm.institutionName}
          colorScheme={coshhForm.isStock ? "blue" : "gray"}
          fontSize="xxs"
        />
      </HStack>
      {coshhForm.isLocked && (
        <Alert status="info">
          <AlertIcon />
          COSHH forms use this template, so its sections and fields can&apos;t
          change. To make a new version, use &quot;Import as new template&quot;
          on COSHH Form Management.
        </Alert>
      )}
      {!coshhForm.canManage && !coshhForm.isLocked && (
        <Alert status="info">
          <AlertIcon />
          You can view this template but not change it.
        </Alert>
      )}
      <Area />
      <HStack align="start" spacing={6} w="full">
        <Section coshhForm={coshhForm} />
      </HStack>
    </DefaultContentLayout>
  );
};
