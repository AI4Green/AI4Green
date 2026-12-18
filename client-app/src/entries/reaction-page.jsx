import "config/i18n";

import { ChakraProvider } from "@chakra-ui/react";
import { EmbeddedCoshh } from "components/coshh-forms/form";
import { WorkupCard } from "components/workups";
import { BackendApiProvider } from "contexts";
import React from "react";
import { createPortal } from "react-dom";
import { createRoot } from "react-dom/client";

/*
 * The single React entry for the Jinja reaction page. It mounts one root with
 * one ChakraProvider and renders each widget into its own mount point on the
 * page through a portal. Every ChakraProvider renders its own toast region,
 * and they all share Chakra's toast store, so separate roots would show each
 * toast once per root. Add new widgets for this page here as another portal,
 * not as another entry.
 *
 * Mount points (each passes the reaction's names as data attributes):
 * - `#coshh-form-root`: the reaction's COSHH form.
 * - `.workup-form-root`: a workup card, one for the workup and one for the
 *   purification, chosen by `data-category`. Whether the user can edit comes
 *   from the API, which checks it on every write anyway.
 *
 * Known dev-only quirk: StrictMode sets up Chakra v2's modal focus lock twice,
 * so with the Vite dev server a modal briefly takes focus away from its first
 * field (showing its validation message early), focus jumps to the page's
 * "Skip to main content" link when the modal closes, and the modal may not
 * reopen. Production builds don't do the double setup, so none of this happens
 * there.
 */
const WORKUP_CATEGORIES = new Set(["WORKUP", "PURIFICATION"]);

const rootElement = document.getElementById("reaction-page-react-root");
const coshhElement = document.getElementById("coshh-form-root");
const workupElements = Array.from(
  document.querySelectorAll(".workup-form-root"),
).filter(
  ({ dataset }) =>
    WORKUP_CATEGORIES.has(dataset.category) && Boolean(dataset.reactionId),
);

if (rootElement && (coshhElement || workupElements.length > 0)) {
  createRoot(rootElement).render(
    <React.StrictMode>
      <ChakraProvider resetCSS={false}>
        <BackendApiProvider>
          {coshhElement &&
            createPortal(
              <EmbeddedCoshh
                reactionId={coshhElement.dataset.reactionId}
                initialFormId={coshhElement.dataset.formId || null}
                workgroupId={Number(coshhElement.dataset.workgroupId)}
                workbookName={coshhElement.dataset.workbookName}
              />,
              coshhElement,
            )}
          {workupElements.map((element) =>
            createPortal(
              <WorkupCard
                workgroupId={Number(element.dataset.workgroupId)}
                workbook={element.dataset.workbookName}
                reaction={element.dataset.reactionId}
                category={element.dataset.category}
              />,
              element,
              element.dataset.category,
            ),
          )}
        </BackendApiProvider>
      </ChakraProvider>
    </React.StrictMode>,
  );
}
