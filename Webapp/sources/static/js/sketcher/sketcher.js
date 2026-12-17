/**
 * Runs on page load, sets up the sketchers,
 * switches to the active editor and sets up the click event to switch in the future,
 * and if save is enabled, calls functions to reload, lock, and set up the autosave if needed
 */
$(async function () {
  /*
    Need to move the functions that are used in search.js into utils to only have to load this script when making the actual reaction page
     */

  showSketcherLoadingCircle();
  await setupNewKetcherSketcher();

  // sleep used to allow sketchers to load scripts and make js Objects
  await sleep(1000);
  // sketcher changes when user clicks radio button
  await switchActiveEditor();

  $('input[name="sketcher-select"]').click(function () {
    switchActiveEditor();
  });
  if (checkIfSaveEnabled()) {
    //
    await reloadReaction();
    setupSketcherAutosave();
    sketcherLockHandler();
  }
  hideSketcherLoadingCircle();
  // Use Promise.race to give setupNewMarvinSketcher() a maximum of 2 seconds
  // try {
  //   await Promise.race([
  //     setupNewMarvinSketcher(),
  //     new Promise((_, reject) => {
  //       setTimeout(() => {
  //         reject(new Error("Timeout after 2 seconds"));
  //       }, 2000);
  //     }),
  //   ]);
  // } catch (error) {
  //   abortMarvinSketcherCreation();
  //   console.error(error);
  //   // Handle errors or take appropriate action
  // }
});

/**
 * Event listener for the retrosynthesis-export button click
 * Exports the SMILES of either a single structure or the product to the retrosynthesis page
 * @return {Promise<void>}
 */
async function exportDataToRetrosynthesis() {
  let smiles = await exportSmilesFromActiveEditor();
  if (smiles.includes(">>")) {
    smiles = smiles.split(">>")[1];
  }
  window.open(`/retrosynthesis/${smiles}`, "_blank");
}

/**
 * Event listener for the "Example" button click
 * Calls a function to load example smiles into the selected sketcher.
 */
function loadExampleSmiles() {
  let selectedSketcher = $('input[name="sketcher-select"]:checked').attr("id");
  if (selectedSketcher === "marvin-select") {
    marvinExampleSmiles();
  } else if (selectedSketcher === "ketcher-select") {
    ketcherExampleSmiles();
  }
}

/**
 * Adds the reaction table rendered template from the response to the page HTML.
 * Calls the required functions to enable reaction table autofill/styling
 * @param {Object} data - The AJAX response object
 */
function generateReactionTable(data) {
  $("#reaction-table-div").html(data.reactionTable).show(); // Sends data to the reaction table
  initialiseReactionTable();
  $("#action-summary").show();
  $("#js-reaction-name2").val($("#js-reaction-name").val());
  // initial mass and equivalents to highlight
  let limitingReactantTableNumber = String(
    Number($("input[name='reactant-limiting']:checked").val()),
  );
  let colorRoundedReactantMassID =
    "#js-reactant-rounded-mass" + limitingReactantTableNumber;
  autoChangeRequiredStyling2(colorRoundedReactantMassID);

  let colorRoundedReactantAmountID =
    "#js-reactant-rounded-amount" + limitingReactantTableNumber;
  autoChangeRequiredStyling2(colorRoundedReactantAmountID);

  let numberOfReactants = Number($("#js-number-of-reactants").val());
  for (let i = 1; i <= numberOfReactants; i++) {
    autoChangeRequiredStyling2("#js-reactant-equivalent" + i);
    autoChangeRequiredStyling2("#js-reactant-physical-form" + i);
  }
  let numberOfProducts = Number($("#js-number-of-products").val());
  for (let i = 1; i <= numberOfProducts; i++) {
    autoChangeRequiredStyling2("#js-product-physical-form" + i);
  }
}

function checkReactionTableElement(elementId, nullValue) {
  let hasData = false;

  const $elements = $(`[id^="${elementId}"]`);

  console.log(
    `Searching for prefix: ${elementId}. Found: ${$elements.length} elements.`,
  );

  $elements.each(function () {
    const val = $(this).val().trim();

    // 2. Logic: If it's not empty and not the placeholder, we have data!
    if (val !== "" && val !== nullValue) {
      console.log("Data found in:", this.id, "Value:", val);
      hasData = true;
      return false; // break the loop early if any data is found
    }
  });

  return hasData;
}

/**
 * checks to see if reaction table is filled, and if it is warn user that editing sketcher will erase that data
 */
function sketcherDataLossHandler() {
  const $reactionDiv = $("#reaction-table-div");
  const tutorial_mode = $("#js-tutorial").val();

  if (tutorial_mode === "yes") {
    return true;
  }

  const fieldsToCheck = [
    { id: "js-reactant-rounded-mass", nullVal: "-" },
    { id: "js-reactant-physical-form", nullVal: "-select-" },
    { id: "js-product-physical-form", nullVal: "-select-" },
    { id: "js-reagent-table-row", nullVal: "" },
    { id: "js-solvent-table-row", nullVal: "" },
  ];

  const hasData = fieldsToCheck.some((field) => {
    return checkReactionTableElement(field.id, field.nullVal);
  });

  const isNovelCompound =
    $reactionDiv.children().first().attr("id") ===
    "js-novel-compound-input-form";

  if (hasData && !isNovelCompound) {
    const text =
      "Please note that any reaction data already inputted will be lost. \n\nThis cannot be undone. \n\nDo you wish to continue?";
    return confirm(text);
  }

  return true;
}

/**
 * Calls functions to reload the reaction sketcher, and reaction table if data for it is found in the json object
 */
async function reloadReaction() {
  // disable select sketcher buttons until SMILES are loaded into sketcher
  flashUserSaveMessage("Loading Reaction Table...", 5000);
  $("#js-load-status").val("loading");
  let $sketcherSelectRadioButtons = $('input[name="sketcher-select"]');
  $sketcherSelectRadioButtons.prop("disabled", true);

  // load reaction to sketcher from RXN file or from SMILES
  await reloadSketcher();

  $sketcherSelectRadioButtons.prop("disabled", false);

  // show compound if reloading a reaction where the reaction table has previously been loaded and description is in json
  let js_reaction_table_data = JSON.parse(
    document.getElementById("js-reaction-table-data").value,
  );
  if (Object.keys(js_reaction_table_data).includes("reaction_description")) {
    await reloadReactionTable(js_reaction_table_data);
  }
  await updateFileAttachmentList();

  let js_summary_table_data = JSON.parse($("#js-summary-table-data").val());
  // load summary table if it has previously been loaded, element sustainability is used because this is autofilled upon load.
  if (js_summary_table_data["element_sustainability"] !== "undefined") {
    setTimeout(() => showSummary("reload"), 1000);
  }
  $("#js-load-status").val("loaded");
  if (ifCurrentUserIsNotCreator()) {
    controlNonCreatorFunctionality();
  }
}

function reloadReactionTable(reactionTableData) {
  let workbook = $("#js-active-workbook").val();
  let workgroup = $("#js-active-workgroup-id").val();
  let reactionID = $("#js-reaction-id").val();
  return fetch("/reload_reaction_table", {
    headers: {
      "Content-Type": "application/json",
    },
    method: "POST",
    body: JSON.stringify({
      reaction_table_data: reactionTableData,
      workbook: workbook,
      workgroup_id: workgroup,
      reaction_id: reactionID,
    }),
  })
    .then(function (response) {
      return response.json();
    })
    .then(function (item) {
      generateReactionTable(item);
      updateAllRequiredStyling();
      $("#js-load-status").val("loaded");
    });
}

/**
 * Loads the reloaded reaction smiles to the active sketcher
 */
async function reloadSketcherFromSmiles(smiles, sketcher) {
  if (sketcher === "marvin-select") {
    marvin.importStructure("cxsmiles", smiles);
    await sleep(500);
  } else if (sketcher === "ketcher-select") {
    // wait for ketcher to load and if it has loaded then reload the scheme
    for (let i = 0; i < 5; i++) {
      let ketcher = await getKetcher();
      if (ketcher !== undefined) {
        ketcher.setMolecule(smiles);
        break;
      } else {
        await sleep(250);
      }
    }
    // sleep used to allow ketcher to load smiles before proceeding
    await sleep(2000);
  }
}

/**
 * Loads the reloaded RXN file to the active sketcher
 */
async function reloadSketcherFromRXN(rxn, sketcher) {
  if (sketcher === "marvin-select") {
    marvin.importStructure("rxn", rxn);
    await sleep(500);
  } else if (sketcher === "ketcher-select") {
    let ketcher = await getKetcher();
    ketcher.setMolecule(rxn);
    // sleep used to allow ketcher to load smiles before proceeding
    await sleep(2000);
  }
}

/**
 * Loads either the reaction RXN file or reaction smiles to the active sketcher
 */
async function reloadSketcher() {
  let reactionSmiles = $("#js-reaction-smiles").val();
  let reactionRXN = $("#js-reaction-rxn").val();
  let selectedSketcher = $('input[name="sketcher-select"]:checked').attr("id");
  // reactionRXN will be None for reactions made before polymer mode deployment
  if (reactionRXN !== "None") {
    await reloadSketcherFromRXN(reactionRXN, selectedSketcher);
  } else {
    await reloadSketcherFromSmiles(reactionSmiles, selectedSketcher);
  }
}

/**
 * Locks the reaction if the current user is not the creator or if the reaction is saved as complete.
 */
function sketcherLockHandler() {
  if (ifCurrentUserIsNotCreator() || $("#js-complete").val() === "complete") {
    $("#marvin-sketcher").css("pointer-events", "none");
    $("#ketcher-sketcher").css("pointer-events", "none");
    $("#demo-button").prop("disabled", true);
    $("#action-button-submit").prop("disabled", true);
  }
}

/**
 * Sets up the autosave functionality for Ketcher and Marvin
 */
function setupSketcherAutosave() {
  if (getKetcher()) {
    setupKetcherAutosave();
  }
  if (marvin) {
    setupMarvinAutosave();
  }
}

/**
 * When a user reloads a reaction they are not the creator of we disable inputs to prevent them editing the reaction
 * We enable the options to print a PDF summary and to download/view file attachments.
 */
function controlNonCreatorFunctionality() {
  $("#page-contents :input").prop("disabled", true);
  $("#print-pdf").prop("disabled", false);
  $("#file-list").find("*").prop("disabled", false);
  $(".delete-file-button").prop("disabled", true);
  // keep the review buttons active for review
  $("#approve-reaction").prop("disabled", false);
  $("#suggest-changes").prop("disabled", false);
  $("#reject-reaction").prop("disabled", false);
  $("#suggest-comment-modal").find(":disabled").prop("disabled", false);
  $("#reject-reaction-modal").find(":disabled").prop("disabled", false);
  // enable collapsable sections
  $(".section-toggle").prop("disabled", false);
  $("#reaction-note-button").hide();
}

/**
 * Fetch request to backend to get the updated reaction attachments in order for the current reaction.
 */
function updateFileAttachmentList() {
  const { workgroup, workbook, reactionID } = getReactionFormVariables();
  return fetch("/get_file_attachment_list", {
    method: "POST",
    body: JSON.stringify({
      workgroup_id: workgroup,
      workbook: workbook,
      reactionID: reactionID,
    }),
    headers: {
      "Content-Type": "application/json",
    },
  })
    .then((response) => response.json()) // Parse the JSON response
    .then((data) => {
      // empty the list of attachments then repopulate with the response data
      $("#file-list").empty();
      showFileAttachmentButtons(data.file_attachments);
    });
}
