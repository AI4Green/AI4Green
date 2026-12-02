import { Checkbox, Text, useToast } from "@chakra-ui/react";
import { GLOBAL_PARAMETERS } from "constants";
import { useBackendApi } from "contexts";
import { useState } from "react";
import { ErrorMessage, InvModal, checkboxProps } from "./ui.jsx";
import { describeError } from "./use-inventory-action.js";
import { attachmentFileName, downloadBlob } from "./utils.jsx";

/**
 * Downloads the inventory for an external audit, as a zip of CSV files.
 * @param {object} props
 * @param {string} props.workgroupName The workgroup whose inventory to export.
 * @param {() => void} props.onClose Called when the modal closes.
 */
export function ExportModal({ workgroupName, onClose }) {
  const { inventory: inventoryApi } = useBackendApi();
  const toast = useToast();
  const [includeArchived, setIncludeArchived] = useState(false);
  const [isLoading, setIsLoading] = useState(false);
  const [error, setError] = useState(null);

  const handleDownload = async () => {
    setIsLoading(true);
    setError(null);
    try {
      const response = await inventoryApi.exportInventory(workgroupName, {
        includeArchived,
      });
      const fileName = attachmentFileName(
        response.headers.get("Content-Disposition"),
        "inventory-export.zip",
      );
      downloadBlob(await response.blob(), fileName);
      toast({
        title: "Inventory exported",
        status: "success",
        duration: GLOBAL_PARAMETERS.ToastDuration,
        isClosable: true,
      });
      onClose();
    } catch (err) {
      setError(await describeError(err));
      setIsLoading(false);
    }
  };

  return (
    <InvModal
      isOpen
      onClose={onClose}
      title="Export inventory"
      actionLabel="Download"
      onAction={handleDownload}
      isLoading={isLoading}
    >
      {error && <ErrorMessage>{error}</ErrorMessage>}
      <Text mb="12px">
        Downloads a zip file for audits. It holds a spreadsheet of containers
        and a ledger of every recorded quantity change, with who made it and
        when.
      </Text>
      <Checkbox
        isChecked={includeArchived}
        onChange={(event) => setIncludeArchived(event.target.checked)}
        {...checkboxProps}
      >
        Include disposed and archived containers
      </Checkbox>
    </InvModal>
  );
}
