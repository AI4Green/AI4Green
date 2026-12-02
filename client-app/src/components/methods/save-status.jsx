import { Text } from "@chakra-ui/react";
import { INV } from "components/inventory/ui";

/**
 * Shows whether a form's latest changes are saved.
 * @param {{ status: "idle" | "saving" | "saved" | "error", error: string | null }} props
 */
export const SaveStatus = ({ status, error }) => {
  if (status === "saving") {
    return (
      <Text as="span" m={0} fontSize="12px" color={INV.muted} role="status">
        Saving…
      </Text>
    );
  }
  if (status === "saved") {
    return (
      <Text as="span" m={0} fontSize="12px" color={INV.accent} role="status">
        Saved
      </Text>
    );
  }
  if (status === "error") {
    return (
      <Text as="span" m={0} fontSize="12px" color={INV.danger} role="alert">
        {error}
      </Text>
    );
  }
  return null;
};
