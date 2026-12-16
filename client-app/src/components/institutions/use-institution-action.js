import { useToast } from "@chakra-ui/react";
import { errorMessage, institutionFetchKeys } from "api";
import { GLOBAL_PARAMETERS } from "constants";
import { useCallback, useState } from "react";
import { useSWRConfig } from "swr";

/**
 * Runs an institution API call: shows a toast with the outcome (the backend's
 * own message when it refuses), then refreshes the data the change affects.
 *
 * @param {number|string} [institutionId] The institution whose data to refresh.
 * @returns {{ run: Function, isBusy: boolean }} `run(call, successMessage,
 *   { refreshProfile })` resolves to the call's result, or undefined if it failed.
 */
export const useInstitutionAction = (institutionId) => {
  const toast = useToast();
  const { mutate } = useSWRConfig();
  const [isBusy, setIsBusy] = useState(false);

  const run = useCallback(
    async (call, successMessage, { refreshProfile = false } = {}) => {
      setIsBusy(true);
      try {
        const result = await call();
        toast({
          title: successMessage,
          status: "success",
          duration: GLOBAL_PARAMETERS.ToastDuration,
          isClosable: true,
          position: "top",
        });
        const refreshes = [
          mutate(institutionFetchKeys.institutionsList),
          mutate(institutionFetchKeys.allInstitutions),
          // a transfer changes the workgroup's transfers and both
          // institutions' pages
          mutate(
            (key) =>
              typeof key === "string" &&
              (key.startsWith("workgroup-transfers") ||
                key.startsWith("institutions/")),
          ),
        ];
        if (institutionId) {
          refreshes.push(
            mutate(institutionFetchKeys.institution(institutionId)),
            mutate(institutionFetchKeys.pendingMemberships(institutionId)),
            mutate(institutionFetchKeys.workgroupRequests(institutionId)),
          );
        }
        // the user's own memberships are listed by /api/users/me
        if (refreshProfile) refreshes.push(mutate("users/me"));
        await Promise.all(refreshes);
        return result;
      } catch (error) {
        toast({
          title: await errorMessage(error),
          status: "error",
          duration: GLOBAL_PARAMETERS.ToastDurationLong,
          isClosable: true,
          position: "top",
        });
        return undefined;
      } finally {
        setIsBusy(false);
      }
    },
    [institutionId, mutate, toast],
  );

  return { run, isBusy };
};
