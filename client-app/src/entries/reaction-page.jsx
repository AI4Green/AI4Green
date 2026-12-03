import "config/i18n";

import { ChakraProvider } from "@chakra-ui/react";
import { EmbeddedCoshh } from "components/coshh-forms/form";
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
 */

const rootElement = document.getElementById("reaction-page-react-root");
const coshhElement = document.getElementById("coshh-form-root");

if (rootElement && coshhElement) {
  const { reactionId, workgroupName, workbookName, formId } =
    coshhElement.dataset;

  createRoot(rootElement).render(
    <React.StrictMode>
      <ChakraProvider resetCSS={false}>
        <BackendApiProvider>
          {createPortal(
            <EmbeddedCoshh
              reactionId={reactionId}
              initialFormId={formId || null}
              workgroupName={workgroupName}
              workbookName={workbookName}
            />,
            coshhElement,
          )}
        </BackendApiProvider>
      </ChakraProvider>
    </React.StrictMode>,
  );
}
