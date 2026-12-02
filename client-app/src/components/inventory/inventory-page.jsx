import { Flex, Select, Text, VisuallyHidden } from "@chakra-ui/react";
import { useChemInventoryConnection, useWorkgroupInventory } from "api";
import { useId, useMemo, useState } from "react";
import { Link as RouterLink, useNavigate, useParams } from "react-router-dom";
import InventoryBrowser from "./inventory-browser.jsx";
import { SegmentButton } from "./inventory-filters.jsx";
import ChemInventoryView from "./cheminventory-view.jsx";
import { ChemInventoryModal } from "./cheminventory-modal.jsx";
import { AddStockModal } from "./add-stock-modal.jsx";
import { ExportModal } from "./export-modal.jsx";
import { GuestsModal } from "./guests-modal.jsx";
import { HistoryDrawer } from "./history-drawer.jsx";
import { ImportModal } from "./import-modal.jsx";
import { AdjustModal, DisposeModal, MoveModal } from "./item-modals.jsx";
import { INV, InvButton, InvPage, Muted, controlProps } from "./ui.jsx";

const SOURCES = {
  ai4green: "ai4green",
  chemInventory: "cheminventory",
};

/**
 * Switches between the AI4Green inventory and the workgroup's ChemInventory.
 * @param {object} props
 * @param {string} props.source The selected source.
 * @param {(source: string) => void} props.onChange Called with the new source.
 */
const SourceToggle = ({ source, onChange }) => (
  <Flex role="group" aria-label="Inventory source">
    <SegmentButton
      position="first"
      isPressed={source === SOURCES.ai4green}
      onClick={() => onChange(SOURCES.ai4green)}
    >
      AI4Green
    </SegmentButton>
    <SegmentButton
      position="last"
      isPressed={source === SOURCES.chemInventory}
      borderLeftWidth={source === SOURCES.ai4green ? "1px" : 0}
      borderLeftColor={source === SOURCES.ai4green ? INV.accent : undefined}
      onClick={() => onChange(SOURCES.chemInventory)}
    >
      ChemInventory
    </SegmentButton>
  </Flex>
);

/**
 * Switches between the inventories the user can open: their workgroups' own
 * and those shared with them. Only shown when there's more than one.
 * @param {object} props
 * @param {string} props.current The workgroup whose inventory is shown.
 * @param {{ workgroup: string, isGuest: boolean, via: string | null }[]} props.inventories
 */
const InventorySwitcher = ({ current, inventories }) => {
  const navigate = useNavigate();
  const selectId = useId();

  return (
    <Flex align="center" gap="8px">
      <VisuallyHidden as="label" htmlFor={selectId}>
        Inventory
      </VisuallyHidden>
      <Select
        id={selectId}
        {...controlProps}
        w="auto"
        maxW="100%"
        value={current}
        onChange={(event) =>
          navigate(`/inventory/${encodeURIComponent(event.target.value)}`)
        }
      >
        {inventories.map(({ workgroup, isGuest }) => (
          <option key={workgroup} value={workgroup}>
            {isGuest ? `${workgroup} (shared with you)` : workgroup}
          </option>
        ))}
      </Select>
    </Flex>
  );
};

/**
 * Workgroup inventory page, routed at /inventory/:workgroupName.
 * Keyed by workgroup, so switching inventories starts with fresh filters and
 * no open dialogs.
 */
export default function InventoryPage() {
  const { workgroupName } = useParams();
  return (
    <WorkgroupInventory key={workgroupName} workgroupName={workgroupName} />
  );
}

/**
 * Shows the AI4Green inventory, or, when the server has ChemInventory set up,
 * a search of the workgroup's ChemInventory stock.
 * Loading the AI4Green inventory is handled by the surrounding Suspense
 * boundary; the ChemInventory connection loads separately so it can't hold
 * the page up.
 * @param {object} props
 * @param {string} props.workgroupName The workgroup whose inventory to show.
 */
function WorkgroupInventory({ workgroupName }) {
  const { data: inventory } = useWorkgroupInventory(workgroupName);
  const data = inventory.compounds;
  // canEdit: may use stock (PIs and senior researchers, including those of
  // guest workgroups). canManage: may run the inventory itself (the owning
  // workgroup's PIs and senior researchers only). The backend enforces both;
  // here they just hide actions that would fail.
  const { canEdit, canManage, isGuest, viaWorkgroup } = inventory.permissions;
  const inventories = inventory.inventories ?? [];

  const { data: connection, mutate: mutateConnection } =
    useChemInventoryConnection(workgroupName);
  const showSourceToggle = Boolean(connection?.available);
  const [source, setSource] = useState(SOURCES.ai4green);
  const isChemInventory = showSourceToggle && source === SOURCES.chemInventory;

  // The open modal or drawer, or null. `type` is an item action (adjust |
  // move | dispose | history), addContainer, addStock, import, export, guests
  // or chemInventory.
  const [dialog, setDialog] = useState(null);

  // The compound each container belongs to, so item actions can show its name
  const compoundByItemId = useMemo(
    () => new Map(data.flatMap((wc) => wc.items.map((item) => [item.id, wc]))),
    [data],
  );

  // action is one of: adjust | move | dispose | history
  const handleItemAction = (action, item) =>
    setDialog({ type: action, item, wc: compoundByItemId.get(item.id) });
  const handleAddContainer = (wc) => setDialog({ type: "addContainer", wc });
  const handleAddStock = () => setDialog({ type: "addStock" });
  const handleImport = () => setDialog({ type: "import" });
  const handleExport = () => setDialog({ type: "export" });
  const handleShare = () => setDialog({ type: "guests" });
  const handleOpenChemInventorySettings = () =>
    setDialog({ type: "chemInventory" });
  const closeDialog = () => setDialog(null);

  const handleChemInventoryChanged = async (isConnected) => {
    await mutateConnection();
    if (isConnected) setSource(SOURCES.chemInventory);
  };

  // props shared by the modals and drawer for a single container
  const itemDialogProps = dialog?.item && {
    workgroupName,
    item: dialog.item,
    compound: dialog.wc.compound,
    onClose: closeDialog,
  };

  return (
    <InvPage
      breadcrumb={`Workgroups / ${workgroupName}`}
      title="Inventory"
      actions={
        isChemInventory ? (
          connection.canManage && (
            <InvButton onClick={handleOpenChemInventorySettings}>
              ChemInventory settings
            </InvButton>
          )
        ) : (
          <>
            <InvButton as={RouterLink} to="locations">
              Manage locations
            </InvButton>
            {canManage && (
              <>
                <InvButton onClick={handleShare}>Share</InvButton>
                <InvButton onClick={handleImport}>Import CSV</InvButton>
                <InvButton onClick={handleExport}>Export</InvButton>
              </>
            )}
            {canEdit && (
              <InvButton primary onClick={handleAddStock}>
                + Add stock
              </InvButton>
            )}
          </>
        )
      }
    >
      {(inventories.length > 1 || isGuest) && (
        <Flex align="center" gap="12px" wrap="wrap">
          {inventories.length > 1 && (
            <InventorySwitcher
              current={workgroupName}
              inventories={inventories}
            />
          )}
          {isGuest && (
            <Muted fontSize="14px">
              Shared with{" "}
              <Text as="b" color={INV.ink}>
                {viaWorkgroup}
              </Text>{" "}
              by {workgroupName}
            </Muted>
          )}
        </Flex>
      )}

      {showSourceToggle && (
        <SourceToggle source={source} onChange={setSource} />
      )}

      {isChemInventory ? (
        <ChemInventoryView
          // a new connection may search a different inventory, so start afresh
          key={connection.connectedAt ?? "not-connected"}
          workgroupName={workgroupName}
          connection={connection}
          onOpenSettings={handleOpenChemInventorySettings}
        />
      ) : (
        <InventoryBrowser
          key="ai4green"
          workgroupName={workgroupName}
          compounds={data}
          canEdit={canEdit}
          onItemAction={handleItemAction}
          onAddContainer={handleAddContainer}
        />
      )}

      {dialog?.type === "adjust" && <AdjustModal {...itemDialogProps} />}
      {dialog?.type === "move" && (
        <MoveModal {...itemDialogProps} locations={inventory.locations} />
      )}
      {dialog?.type === "dispose" && <DisposeModal {...itemDialogProps} />}
      {dialog?.type === "history" && <HistoryDrawer {...itemDialogProps} />}
      {(dialog?.type === "addContainer" || dialog?.type === "addStock") && (
        <AddStockModal
          workgroupName={workgroupName}
          compounds={data}
          locations={inventory.locations}
          workbooks={inventory.workbooks}
          workgroupCompound={dialog.wc}
          canAddNewCompound={canManage}
          onClose={closeDialog}
        />
      )}
      {dialog?.type === "import" && (
        <ImportModal
          workgroupName={workgroupName}
          workbooks={inventory.workbooks}
          onClose={closeDialog}
        />
      )}
      {dialog?.type === "guests" && (
        <GuestsModal workgroupName={workgroupName} onClose={closeDialog} />
      )}
      {dialog?.type === "export" && (
        <ExportModal workgroupName={workgroupName} onClose={closeDialog} />
      )}
      {dialog?.type === "chemInventory" && connection && (
        <ChemInventoryModal
          workgroupName={workgroupName}
          connection={connection}
          onChanged={handleChemInventoryChanged}
          onClose={closeDialog}
        />
      )}
    </InvPage>
  );
}
