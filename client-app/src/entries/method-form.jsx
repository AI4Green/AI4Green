import "config/i18n";

import { ChakraProvider } from "@chakra-ui/react";
import { MethodCard } from "components/methods";
import { BackendApiProvider } from "contexts";
import React from "react";
import { createRoot } from "react-dom/client";

/*
 * Mounts the method card on `.method-form-root` on the reaction page. The Jinja
 * template passes the reaction's names as data attributes; whether the user can
 * edit comes from the API, which checks it on every write anyway.
 *
 * The same dev-only StrictMode quirk with Chakra modals as the workup cards
 * applies (see entries/workup-form.jsx).
 */
document.querySelectorAll(".method-form-root").forEach((rootElement) => {
  const { reactionId, workgroupName, workbookName } = rootElement.dataset;
  if (!reactionId) return;

  createRoot(rootElement).render(
    <React.StrictMode>
      <ChakraProvider resetCSS={false}>
        <BackendApiProvider>
          <MethodCard
            workgroup={workgroupName}
            workbook={workbookName}
            reaction={reactionId}
          />
        </BackendApiProvider>
      </ChakraProvider>
    </React.StrictMode>,
  );
});
